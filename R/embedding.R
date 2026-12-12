
#' Retrieve a two-dimensional embedding
#'
#' Retrieves a precomputed two-dimensional embedding from a Seurat or
#' SingleCellExperiment object.
#' If no reduction is specified, UMAP, t-SNE, or the first two PCA
#' dimensions are searched in this order.
#'
#' @param object A Seurat or SingleCellExperiment object.
#' @param reduction Optional name of the dimensional reduction to use.
#'
#' @return A two-column matrix containing the embedding coordinates.
#' @keywords internal
.get_embedding <- function(object, reduction = NULL) {
  
  # Identify object type
  is_seurat <- inherits(object, "Seurat")
  is_sce <- inherits(object, "SingleCellExperiment")
  
  if (!is_seurat && !is_sce) {
    stop(
      "object must be a Seurat or SingleCellExperiment object."
    )
  }
  
  # Retrieve available reductions
  if (is_seurat) {
    available_reductions <- SeuratObject::Reductions(object)
  } else {
    available_reductions <- SingleCellExperiment::reducedDimNames(object)
  }
  
  if (length(available_reductions) == 0) {
    stop("No dimensional reductions were found in the object.")
  }
  
  # Normalize names to support different capitalization and separators
  normalize_reduction <- function(x) {
    tolower(gsub("[^[:alnum:]]", "", x))
  }
  
  normalized_names <- normalize_reduction(available_reductions)
  
  # User-specified reduction
  if (!is.null(reduction)) {
    
    selected_index <- which(
      normalized_names == normalize_reduction(reduction)
    )
    
    if (length(selected_index) == 0) {
      stop(
        "Reduction '",
        reduction,
        "' was not found in the object. ",
        "Available reductions: ",
        paste(available_reductions, collapse = ", "),
        "."
      )
    }
    
    selected_reduction <- available_reductions[selected_index[1]]
    
  } else {
    
    # Automatic search: UMAP > t-SNE > PCA
    reduction_priority <- c("umap", "tsne", "pca")
    
    selected_reduction <- NULL
    
    for (candidate in reduction_priority) {
      
      selected_index <- which(normalized_names == candidate)
      
      if (length(selected_index) > 0) {
        selected_reduction <- available_reductions[selected_index[1]]
        break
      }
    }
    
    if (is.null(selected_reduction)) {
      stop(
        "No suitable dimensional reduction was found. ",
        "Please provide an object containing UMAP, t-SNE, or PCA, ",
        "or specify a reduction explicitly."
      )
    }
  }
  
  # Extract embedding
  if (is_seurat) {
    embedding <- SeuratObject::Embeddings(
      object,
      reduction = selected_reduction
    )
  } else {
    embedding <- SingleCellExperiment::reducedDim(
      object,
      selected_reduction
    )
  }
  
  if (ncol(embedding) < 2) {
    stop(
      "Reduction '",
      selected_reduction,
      "' does not contain at least two dimensions."
    )
  }
  
  embedding <- embedding[, seq_len(2), drop = FALSE]
  
  return(embedding)
}
