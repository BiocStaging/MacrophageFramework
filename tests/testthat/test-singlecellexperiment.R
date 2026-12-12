
# Helper to create a synthetic SingleCellExperiment object
make_test_sce <- function() {
  
  core_genes <- MacrophageFramework:::.get_macrophage_core_ontology()$Gene
  
  genes <- unique(c(test_genes, core_genes))
  cells <- paste0("Cell", seq_len(6))
  
  set.seed(123)
  
  expression <- matrix(
    sample(1:10, length(genes) * length(cells), replace = TRUE),
    nrow = length(genes),
    dimnames = list(genes, cells)
  )
  
  expression[core_genes, ] <- 10
  
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = expression),
    colData = S4Vectors::DataFrame(
      seurat_clusters = rep(c("A", "B", "C"), each = 2)
    )
  )
  
  SingleCellExperiment::reducedDim(sce, "UMAP") <- matrix(
    rnorm(12),
    ncol = 2,
    dimnames = list(cells, c("UMAP1", "UMAP2"))
  )
  
  sce
}


test_that("SingleCellExperiment output preserves the original object", {
  
  sce <- make_test_sce()
  
  result <- MacrophageFramework::analyze_macrophage_profile(
    object = sce,
    detect_macrophages = FALSE,
    macrophage_clusters = c("A", "B", "C"),
    return_format = "SingleCellExperiment",
    save_outputs = FALSE
  )
  
  expect_s4_class(result, "SingleCellExperiment")
  expect_equal(dim(result), dim(sce))
  expect_equal(
    SummarizedExperiment::assayNames(result),
    SummarizedExperiment::assayNames(sce)
  )
  expect_equal(
    SingleCellExperiment::reducedDimNames(result),
    SingleCellExperiment::reducedDimNames(sce)
  )
  expect_true("framework_analyzed" %in%
                colnames(SummarizedExperiment::colData(result)))
  expect_true("MacrophageFramework" %in%
                names(S4Vectors::metadata(result)))
})


test_that("SingleCellExperiment output contains macrophage detector metrics", {
  
  sce <- make_test_sce()
  
  result <- MacrophageFramework::analyze_macrophage_profile(
    object = sce,
    detect_macrophages = TRUE,
    min_core_score = 0,
    return_format = "SingleCellExperiment",
    save_outputs = FALSE
  )
  
  cd <- SummarizedExperiment::colData(result)
  
  expected_columns <- c(
    "macrophage_core_score",
    "macrophage_core_coverage",
    "macrophage_core_coherence",
    "macrophage_detectable"
  )
  
  expect_true(all(expected_columns %in% colnames(cd)))
  expect_equal(nrow(cd), ncol(sce))
})


test_that("SingleCellExperiment output handles empty macrophage selection", {
  
  sce <- make_test_sce()
  
  result <- MacrophageFramework::analyze_macrophage_profile(
    object = sce,
    detect_macrophages = TRUE,
    min_core_score = 1000,
    return_format = "SingleCellExperiment",
    save_outputs = FALSE
  )
  
  expect_s4_class(result, "SingleCellExperiment")
  
  expect_true(all(
    !SummarizedExperiment::colData(result)$framework_analyzed
  ))
  
  expect_equal(dim(result), dim(sce))
})


test_that("explicit cluster assignments are aligned to SCE cell names", {
  
  sce <- make_test_sce()
  
  explicit_clusters <- c(
    Cell6 = "C",
    Cell4 = "B",
    Cell2 = "A",
    Cell5 = "C",
    Cell1 = "A",
    Cell3 = "B"
  )
  
  result <- MacrophageFramework::analyze_macrophage_profile(
    object = sce,
    clusters = explicit_clusters,
    detect_macrophages = FALSE,
    macrophage_clusters = c("A", "B", "C"),
    return_format = "SingleCellExperiment",
    save_outputs = FALSE
  )
  
  expect_equal(
    as.character(
      SummarizedExperiment::colData(result)$seurat_clusters
    ),
    c("A", "A", "B", "B", "C", "C")
  )
})


test_that("SingleCellExperiment output requires SCE input", {
  
  expression <- matrix(1:4, nrow = 2)
  
  expect_error(
    MacrophageFramework::analyze_macrophage_profile(
      expression = expression,
      clusters = c("A", "A"),
      return_format = "SingleCellExperiment"
    ),
    "requires"
  )
})
