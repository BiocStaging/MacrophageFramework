#' Analyze a macrophage expression profile
#'
#' Runs the independent macrophage detector and applies the Macrophage
#' Framework to clusters passing the detector gate. The detector establishes
#' macrophage identity independently from the Framework ontology, whereas the
#' Framework characterizes lineage-associated and functional-state programs.
#'
#' The function accepts a gene-by-cell expression matrix together with
#' cluster assignments, a Seurat object, or a SingleCellExperiment object.
#' For Seurat and SingleCellExperiment objects, expression data and cell
#' embeddings are extracted automatically. Cluster assignments can be
#' retrieved from object metadata or supplied explicitly. The Framework
#' ontology is version 0.4 by default.
#'
#' @param expression A gene-by-cell expression matrix. Ignored when
#'   \code{object} is supplied.
#' @param clusters Optional vector assigning each cell to a cluster.
#'   When \code{object} is a SingleCellExperiment, supplied cluster
#'   assignments are aligned to cell names and must agree with the
#'   corresponding metadata column when it is available. When
#'   \code{object} is a Seurat object, cluster identities are extracted
#'   from the object.
#' @param ontology Optional Framework ontology. If \code{NULL}, the default
#'   ontology is loaded with \code{\link{load_ontology}}.
#' @param object Optional Seurat or SingleCellExperiment object. If supplied,
#'   expression data and cell embeddings are extracted automatically.
#' @param assay Assay to use when \code{object} is supplied. Defaults to
#'   \code{"RNA"} for Seurat objects and \code{"counts"} for
#'   SingleCellExperiment objects.
#' @param layer Expression layer to use when \code{object} is a Seurat
#'   object. If \code{NULL}, available count or data layers are selected
#'   automatically.
#' @param cluster_col Name of the column in \code{colData(object)} containing
#'   cluster assignments when \code{object} is a SingleCellExperiment and
#'   \code{clusters} is not supplied. Defaults to
#'   \code{"seurat_clusters"}.
#' @param reduction Name of the dimensionality reduction used to obtain
#'   the embedding from a Seurat or SingleCellExperiment object.
#'   If \code{NULL}, an available embedding is selected automatically.
#' @param return_format Output format. Either \code{"list"} or
#'   \code{"SingleCellExperiment"}. The latter requires a
#'   SingleCellExperiment input and returns the original object with
#'   Framework results stored in its metadata and cell-level information
#'   added to its \code{colData}.
#' @param detect_macrophages Logical indicating whether the independent
#'   macrophage detector should be run.
#' @param macrophage_clusters Optional vector specifying clusters to analyze
#'   directly. If \code{NULL}, clusters are selected using the macrophage
#'   detector.
#' @param min_core_score Minimum cluster-level macrophage-core score required
#'   for inclusion when macrophage clusters are selected by the detector.
#' @param species Species used for ontology gene mapping. Supported values
#'   include \code{"Human"} and \code{"Mouse"}.
#' @param output_dir Directory in which analysis outputs are saved when
#'   \code{save_outputs = TRUE}.
#' @param save_outputs Logical indicating whether analysis results and
#'   visualization outputs should be written to \code{output_dir}.
#'
#' @return By default, a list containing macrophage detection results,
#'   Framework profiles, similarity, hierarchy, program scores, coverage
#'   and coherence diagnostics, ontology, annotations, embedding
#'   information, and the analyzed cells and clusters. When
#'   \code{return_format = "SingleCellExperiment"}, the original
#'   SingleCellExperiment object is returned with cell-level information
#'   added to \code{colData} and the complete Framework result stored in
#'   \code{metadata}. When \code{save_outputs = TRUE}, the result also
#'   contains paths to the generated output files.
#'

#' @examples
#' ontology <- load_ontology("v0.4")
#'
#' genes <- unique(
#'   ontology$Gene[
#'     !is.na(ontology$Gene) & nzchar(ontology$Gene)
#'   ]
#' )
#'
#' set.seed(1)
#' expression <- matrix(
#'   sample(1:5, length(genes) * 6, replace = TRUE),
#'   nrow = length(genes),
#'   dimnames = list(
#'     genes,
#'     paste0("Cell", seq_len(6))
#'   )
#' )
#'
#' clusters <- rep(c("Cluster1", "Cluster2"), each = 3)
#'
#' result <- analyze_macrophage_profile(
#'   expression = expression,
#'   clusters = clusters,
#'   ontology = ontology,
#'   detect_macrophages = FALSE,
#'   macrophage_clusters = unique(clusters),
#'   species = "Human",
#'   save_outputs = FALSE
#' )
#'
#' head(result$analyzed_cells)
#'
#' @export
analyze_macrophage_profile <- function(
    expression = NULL,
    clusters = NULL,
    ontology = NULL,
    object = NULL,
    assay = NULL,
    layer = NULL,
    cluster_col = "seurat_clusters",
    reduction = NULL,
    detect_macrophages = TRUE,
    macrophage_clusters = NULL,
    min_core_score = 0.1,
    species = "Human",
    output_dir = "MacrophageFramework_output",
    save_outputs = FALSE,
    return_format = c("list", "SingleCellExperiment")
) {

  # ----------------------------------------------------------
  # Output format validation
  # ----------------------------------------------------------
  
  return_format <- match.arg(return_format)
  
  if (
    identical(return_format, "SingleCellExperiment") &&
    !inherits(object, "SingleCellExperiment")
  ) {
    stop(
      "return_format = 'SingleCellExperiment' requires ",
      "'object' to be a SingleCellExperiment object."
    )
  }
  
  # ----------------------------------------------------------
  # Input mode
  # ----------------------------------------------------------
  
  embedding <- NULL
  
  if (!is.null(object)) {
    
    is_seurat <- inherits(object, "Seurat")
    is_sce <- inherits(object, "SingleCellExperiment")
    
    if (!is_seurat && !is_sce) {
      stop(
        "object must be a Seurat or SingleCellExperiment object."
      )
    }
    
    if (is_seurat) {
      
      if (is.null(assay)) {
        assay <- "RNA"
      }
      
      expression <- .extract_seurat_expression(
        object = object,
        assay = assay,
        layer = layer
      )
      
      object_clusters <- .extract_seurat_clusters(
        object = object,
        cells = colnames(expression)
      )
      
      embedding <- .get_embedding(
        object = object,
        reduction = reduction
      )
      
    } else {
      
      if (is.null(assay)) {
        assay <- "counts"
      }
      
      expression <- .extract_sce_expression(
        object = object,
        assay = assay
      )
      
      object_clusters <- .extract_sce_clusters(
        object = object,
        cells = colnames(expression),
        clusters = clusters,
        cluster_col = cluster_col
      )
      
      embedding <- .get_embedding(
        object = object,
        reduction = reduction
      )
    }
    
    clusters <- object_clusters
    
  } else {
    
    if (is.null(expression) || is.null(clusters)) {
      stop(
        "Provide either 'object' or both 'expression' and 'clusters'."
      )
    }
  }


  # ----------------------------------------------------------
  # Basic checks
  # ----------------------------------------------------------

  if (!is.matrix(expression) &&
      !inherits(expression, "Matrix")) {
    stop(
      "expression must be a matrix or sparse Matrix."
    )
  }

  if (is.null(rownames(expression))) {
    stop(
      "expression must have gene names as rownames."
    )
  }

  if (is.null(colnames(expression))) {
    stop(
      "expression must have cell names as colnames."
    )
  }

  if (length(clusters) != ncol(expression)) {
    stop(
      "clusters must contain one label for each cell."
    )
  }

  if (any(is.na(clusters))) {
    stop(
      "clusters must not contain NA values."
    )
  }

  clusters <- as.character(clusters)

  # ----------------------------------------------------------
  # Framework ontology
  # ----------------------------------------------------------

  if (is.null(ontology)) {
    ontology <- load_ontology("v0.4")
  }

  required_columns <- c(
    "Dimension",
    "Program",
    "Gene",
    "Weight"
  )

  if (!all(required_columns %in% colnames(ontology))) {
    stop(
      "Ontology is missing required columns."
    )
  }

  # Identity must not be part of the current Framework ontology.
  if ("Identity" %in% unique(ontology$Dimension)) {
    stop(
      "Current Framework ontology must not contain Identity. ",
      "Macrophage identity is established by the independent detector."
    )
  }

  # ----------------------------------------------------------
  # Independent macrophage detector
  # ----------------------------------------------------------

  if (isTRUE(detect_macrophages)) {

    macrophage_detection <- .detect_macrophage_core(
      expression = expression,
      clusters = clusters,
      min_core_score = min_core_score,
      species = species
    )

    included_clusters <-
      macrophage_detection$included_clusters

  } else {

    if (is.null(macrophage_clusters)) {
      stop(
        "When detect_macrophages = FALSE, ",
        "macrophage_clusters must be provided."
      )
    }

    macrophage_detection <- NULL

    included_clusters <-
      intersect(
        as.character(macrophage_clusters),
        unique(as.character(clusters))
      )

    if (length(included_clusters) == 0) {
      stop(
        "None of the provided macrophage_clusters ",
        "were found in the cluster labels."
      )
    }

    # Create a minimal detector-like table for downstream outputs
    detector_table <- data.frame(
      Cluster = sort(unique(as.character(clusters))),
      Status = ifelse(
        sort(unique(as.character(clusters))) %in% included_clusters,
        "included",
        "excluded"
      ),
      stringsAsFactors = FALSE
    )

  }

  # ----------------------------------------------------------
  # Stop cleanly if no macrophage clusters pass the gate
  # ----------------------------------------------------------

  if (length(included_clusters) == 0) {

    result <- list(
      macrophage_detection = macrophage_detection,
      profile = NULL,
      similarity = NULL,
      hierarchy = NULL,
      scores = NULL,
      detection = NULL,
      coherence = NULL,
      ontology = ontology,
      annotations = NULL,
      embedding = embedding,
      analyzed_cells = character(0),
      analyzed_clusters = character(0),
      output_dir = output_dir,
      saved_files = character(0)
    )

    if (isTRUE(save_outputs)) {
      result$saved_files <- .save_framework_outputs(
        result = result,
        embedding = embedding,
        clusters = clusters,
        output_dir = output_dir
      )
    }

    if (identical(return_format, "SingleCellExperiment")) {
      return(
        .build_sce_output(
          object = object,
          result = result,
          clusters = clusters,
          cluster_col = cluster_col
        )
      )
    }
    
    return(result)
  }

  # ----------------------------------------------------------
  # Restrict Framework analysis to included clusters
  # ----------------------------------------------------------

  keep_cells <- clusters %in% included_clusters

  expression_macrophages <- expression[
    ,
    keep_cells,
    drop = FALSE
  ]

  clusters_macrophages <- clusters[
    keep_cells
  ]

  # ----------------------------------------------------------
  # Run Framework
  # ----------------------------------------------------------

  framework <- .analyze_expression_profile(
    expression = expression_macrophages,
    clusters = clusters_macrophages,
    ontology = ontology,
    species = species
  )

  # ----------------------------------------------------------
  # Annotation
  # ----------------------------------------------------------

  annotations <- .generate_framework_annotations(
    profile = framework$profile,
    ontology = ontology
  )

  # ----------------------------------------------------------
  # Return
  # ----------------------------------------------------------

  result <- list(
    macrophage_detection = macrophage_detection,
    profile = framework$profile,
    similarity = framework$similarity,
    hierarchy = framework$hierarchy,
    scores = framework$scores,
    detection = framework$detection,
    coherence = framework$coherence,
    ontology = ontology,
    annotations = annotations,
    embedding = embedding,
    analyzed_cells = colnames(expression_macrophages),
    analyzed_clusters = included_clusters,
    output_dir = output_dir,
    saved_files = character(0)
  )

  if (isTRUE(save_outputs)) {
    result$saved_files <- .save_framework_outputs(
      result = result,
      embedding = embedding,
      clusters = clusters,
      output_dir = output_dir
    )
  }

  if (identical(return_format, "SingleCellExperiment")) {
    return(
      .build_sce_output(
        object = object,
        result = result,
        clusters = clusters,
        cluster_col = cluster_col
      )
    )
  }
  
  return(result)
}

.build_sce_output <- function(
    object,
    result,
    clusters,
    cluster_col = "seurat_clusters"
) {
  
  if (!inherits(object, "SingleCellExperiment")) {
    stop("object must be a SingleCellExperiment object.")
  }
  
  sce_out <- object
  cells <- colnames(sce_out)
  
  # Align cluster assignments to the original SCE cells
  if (is.null(names(clusters))) {
    
    if (length(clusters) != length(cells)) {
      stop("Cluster assignments do not match the SCE cells.")
    }
    
    names(clusters) <- cells
  }
  
  if (!all(cells %in% names(clusters))) {
    stop("Cluster assignments do not contain all SCE cells.")
  }
  
  clusters <- as.character(clusters[cells])
  names(clusters) <- cells
  
  # Add cluster assignments to colData
  SummarizedExperiment::colData(sce_out)[[cluster_col]] <-
    clusters
  
  # Identify cells analyzed by the Framework
  framework_analyzed <- cells %in% result$analyzed_cells
  
  SummarizedExperiment::colData(sce_out)$framework_analyzed <-
    framework_analyzed
  
  # Add cellular macrophage detector metrics when available
  if (!is.null(result$macrophage_detection)) {
    
    cell_metrics <- result$macrophage_detection$cell_metrics
    
    metric_index <- match(cells, cell_metrics$Cell)
    
    metric_columns <- setdiff(
      colnames(cell_metrics),
      "Cell"
    )
    
    for (metric in metric_columns) {
      
      SummarizedExperiment::colData(sce_out)[[metric]] <-
        cell_metrics[[metric]][metric_index]
    }
  }
  
  # Store the complete Framework result in metadata
  sce_metadata <- S4Vectors::metadata(sce_out)
  
  sce_metadata$MacrophageFramework <- result
  
  S4Vectors::metadata(sce_out) <- sce_metadata
  
  return(sce_out)
}

.extract_seurat_expression <- function(
    object,
    assay = "RNA",
    layer = NULL
) {

  if (!inherits(object, "Seurat")) {
    stop("object must be a Seurat object.")
  }

  if (!assay %in% SeuratObject::Assays(object)) {
    stop("Assay '", assay, "' was not found in the Seurat object.")
  }

  assay_object <- object[[assay]]

  available_layers <- SeuratObject::Layers(assay_object)

  if (is.null(layer)) {

    data_layers <- available_layers[
      grepl("^data", available_layers)
    ]

    count_layers <- available_layers[
      grepl("^counts", available_layers)
    ]

    if (length(count_layers) > 0) {
      layer_names <- count_layers
    } else if (length(data_layers) > 0) {
      layer_names <- data_layers
    } else {
      stop("No data or counts layer found in assay.")
    }

  } else {

    if (!layer %in% available_layers) {
      stop(
        "Layer '", layer,
        "' was not found in assay '", assay, "'."
      )
    }

    layer_names <- layer
  }

  matrices <- lapply(
    layer_names,
    function(x) {
      SeuratObject::LayerData(
        object = assay_object,
        layer = x
      )
    }
  )

  if (length(matrices) == 1) {
    expression <- matrices[[1]]
  } else {

    common_genes <- Reduce(
      intersect,
      lapply(matrices, rownames)
    )

    if (length(common_genes) == 0) {
      stop("No common genes found across expression layers.")
    }

    matrices <- lapply(
      matrices,
      function(x) x[common_genes, , drop = FALSE]
    )

    expression <- do.call(
      cbind,
      matrices
    )
  }

  common_cells <- intersect(
    colnames(expression),
    colnames(object)
  )

  if (length(common_cells) == 0) {
    stop("No common cells between expression layer and Seurat object.")
  }

  expression <- expression[
    ,
    common_cells,
    drop = FALSE
  ]

  return(expression)
}

# ============================================================
# Internal: extract SingleCellExperiment expression
# ============================================================

.extract_sce_expression <- function(
    object,
    assay = "counts"
) {
  
  if (!inherits(object, "SingleCellExperiment")) {
    stop("object must be a SingleCellExperiment object.")
  }
  
  available_assays <- SummarizedExperiment::assayNames(object)
  
  if (!assay %in% available_assays) {
    stop(
      "Assay '", assay,
      "' was not found in the SingleCellExperiment object. ",
      "Available assays: ",
      paste(available_assays, collapse = ", "),
      "."
    )
  }
  
  expression <- SummarizedExperiment::assay(
    object,
    assay
  )
  
  if (is.null(rownames(expression))) {
    stop("The selected assay must have gene names as rownames.")
  }
  
  if (is.null(colnames(expression))) {
    stop("The selected assay must have cell names as colnames.")
  }
  
  return(expression)
}

# ============================================================
# Internal: extract SingleCellExperiment clusters
# ============================================================

.extract_sce_clusters <- function(
    object,
    cells,
    clusters = NULL,
    cluster_col = "seurat_clusters"
) {
  
  if (!inherits(object, "SingleCellExperiment")) {
    stop("object must be a SingleCellExperiment object.")
  }
  
  cell_metadata <- SummarizedExperiment::colData(object)
  
  metadata_clusters <- NULL
  
  if (cluster_col %in% colnames(cell_metadata)) {
    
    metadata_clusters <- as.character(
      cell_metadata[[cluster_col]]
    )
    
    names(metadata_clusters) <- colnames(object)
  }
  
  if (is.null(clusters)) {
    
    if (is.null(metadata_clusters)) {
      stop(
        "Cluster assignments were not provided and column '",
        cluster_col,
        "' was not found in colData(object)."
      )
    }
    
    clusters <- metadata_clusters
    
  } else {
    
    if (is.null(names(clusters))) {
      
      if (length(clusters) != ncol(object)) {
        stop(
          "The supplied clusters vector must contain one label ",
          "for each cell in the SingleCellExperiment object."
        )
      }
      
      names(clusters) <- colnames(object)
    }
    
    if (anyDuplicated(names(clusters))) {
      stop("The supplied clusters vector contains duplicated cell names.")
    }
    
    if (!all(cells %in% names(clusters))) {
      stop(
        "The supplied clusters vector does not contain all analyzed cells."
      )
    }
    
    clusters <- as.character(clusters[cells])
    names(clusters) <- cells
    
    if (!is.null(metadata_clusters)) {
      
      metadata_aligned <- metadata_clusters[cells]
      
      if (!identical(
        unname(clusters),
        unname(metadata_aligned)
      )) {
        stop(
          "The supplied clusters vector does not match column '",
          cluster_col,
          "' in colData(object)."
        )
      }
    }
  }
  
  clusters <- clusters[cells]
  
  if (any(is.na(clusters))) {
    stop("Some analyzed cells have missing cluster assignments.")
  }
  
  clusters <- as.character(clusters)
  names(clusters) <- cells
  
  return(clusters)
}

# ============================================================
# Internal: extract Seurat clusters
# ============================================================

.extract_seurat_clusters <- function(
    object,
    cells
) {

  clusters <- Seurat::Idents(object)

  if (is.null(names(clusters))) {
    stop("Seurat identities do not have cell names.")
  }

  clusters <- clusters[cells]

  if (any(is.na(clusters))) {
    stop("Some analyzed cells have missing cluster identities.")
  }

  return(as.character(clusters))
}

# ============================================================
# Internal: core Framework analysis
# ============================================================

.analyze_expression_profile <- function(
    expression,
    clusters,
    ontology,
    species = "Human"
) {

  # ----------------------------------------------------------
  # Cell-level scores
  # ----------------------------------------------------------
  gene_mapping <- .resolve_ontology_genes(
    ontology = ontology,
    expression_genes = rownames(expression),
    species = species
  )

  ontology <- gene_mapping$ontology

  scores <- score_programs(
    expression = expression,
    ontology = ontology
  )

  detection <- calculate_detection_coverage(
    expression = expression,
    ontology = ontology
  )

  # ----------------------------------------------------------
  # Cluster-level scores
  # ----------------------------------------------------------

  cluster_scores <- summarize_cluster_scores(
    scores$scores,
    clusters
  )

  cluster_coverage <- summarize_cluster_scores(
    detection,
    clusters
  )

  # ----------------------------------------------------------
  # Coherence
  # ----------------------------------------------------------

  cell_coherence <- calculate_program_coherence(
    expression = expression,
    ontology = ontology
  )

  cluster_coherence <- summarize_cluster_coherence(
    cell_coherence,
    clusters
  )

  # ----------------------------------------------------------
  # Multidimensional profile
  # ----------------------------------------------------------

  profile <- create_cluster_profile(
    cluster_scores = cluster_scores,
    cluster_coverage = cluster_coverage,
    cluster_coherence = cluster_coherence$median,
    cluster_coherence_IQR = cluster_coherence$IQR
  )

  # ----------------------------------------------------------
  # Similarity
  # ----------------------------------------------------------

  similarity <- calculate_similarity_matrix(
    profile
  )

  # ----------------------------------------------------------
  # Hierarchical ranking
  # ----------------------------------------------------------

  hierarchy <- rank_programs_by_dimension(
    profile,
    ontology = ontology
  )

  return(
    list(
      profile = profile,
      similarity = similarity,
      hierarchy = hierarchy,
      scores = scores$scores,
      detection = detection,
      coherence = cell_coherence,
      gene_resolution = gene_mapping$diagnostics
    )
  )
}

