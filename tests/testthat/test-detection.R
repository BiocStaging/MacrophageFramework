test_that("macrophage core detector returns valid results", {
  
  core_ontology <- MacrophageFramework:::.get_macrophage_core_ontology()
  core_genes <- unique(core_ontology$Gene)
  
  genes <- unique(c(test_genes, core_genes))
  cells <- paste0("Cell", seq_len(6))
  
  set.seed(1)
  
  expression <- matrix(
    sample(1:5, length(genes) * length(cells), replace = TRUE),
    nrow = length(genes),
    dimnames = list(genes, cells)
  )
  
  expression[core_genes, ] <- 10
  
  clusters <- rep(c("Cluster1", "Cluster2"), each = 3)
  
  result <- MacrophageFramework:::.detect_macrophage_core(
    expression = expression,
    clusters = clusters,
    min_core_score = 0.1,
    species = "Human"
  )
  
  expect_type(result, "list")
  expect_true(all(c(
    "cluster_metrics",
    "cell_metrics",
    "included_clusters",
    "excluded_clusters"
  ) %in% names(result)))
  
  expect_equal(nrow(result$cell_metrics), 6)
  expect_equal(nrow(result$cluster_metrics), 2)
  expect_true(all(result$cluster_metrics$Status == "included"))
})


test_that("macrophage detection is enabled by default", {
  
  core_ontology <- MacrophageFramework:::.get_macrophage_core_ontology()
  core_genes <- unique(core_ontology$Gene)
  
  genes <- unique(c(test_genes, core_genes))
  cells <- paste0("Cell", seq_len(6))
  
  set.seed(1)
  
  expression <- matrix(
    sample(1:5, length(genes) * length(cells), replace = TRUE),
    nrow = length(genes),
    dimnames = list(genes, cells)
  )
  
  expression[core_genes, ] <- 10
  
  clusters <- rep(c("Cluster1", "Cluster2"), each = 3)
  
  result <- MacrophageFramework::analyze_macrophage_profile(
    expression = expression,
    clusters = clusters,
    save_outputs = FALSE
  )
  
  expect_true(is.list(result$macrophage_detection))
  expect_true(length(result$macrophage_detection$included_clusters) > 0)
})

test_that("macrophage detector normalizes expression and rejects empty libraries", {

  expression <- matrix(
    c(10, 5, 2, 8, 4, 6),
    nrow = 2,
    dimnames = list(c("CD68", "CSF1R"), c("Cell1", "Cell2", "Cell3"))
  )

  normalized <- MacrophageFramework:::.normalize_expression_for_detection(
    expression
  )

  expect_equal(dim(normalized), dim(expression))
  expect_true(all(is.finite(normalized)))
  expect_equal(colnames(normalized), colnames(expression))

  expression[, 3] <- 0

  expect_error(
    MacrophageFramework:::.normalize_expression_for_detection(expression),
    "positive library size"
  )
})


test_that("macrophage core detector rejects empty libraries", {

  expression <- matrix(
    0,
    nrow = 2,
    ncol = 2,
    dimnames = list(c("CD68", "CSF1R"), c("Cell1", "Cell2"))
  )

  expect_error(
    MacrophageFramework:::.detect_macrophage_core(
      expression = expression,
      clusters = c("Cluster1", "Cluster2"),
      species = "Human"
    ),
    "positive library size"
  )
})
