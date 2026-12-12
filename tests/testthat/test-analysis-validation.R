
test_that("analyze_macrophage_profile rejects unsupported objects", {
  expect_error(
    analyze_macrophage_profile(object = list()),
    "object must be a Seurat or SingleCellExperiment object"
  )
})


test_that("analyze_macrophage_profile requires valid input", {
  expect_error(
    analyze_macrophage_profile(
      ontology = test_ontology
    ),
    "Provide either 'object' or both"
  )
  
  expect_error(
    analyze_macrophage_profile(
      expression = test_log,
      ontology = test_ontology
    ),
    "Provide either 'object' or both"
  )
})


test_that("analyze_macrophage_profile validates expression type", {
  expect_error(
    analyze_macrophage_profile(
      expression = as.data.frame(test_log),
      clusters = cluster_labels,
      ontology = test_ontology
    ),
    "expression must be a matrix or sparse Matrix"
  )
})


test_that("analyze_macrophage_profile requires gene and cell names", {
  expr <- test_log
  rownames(expr) <- NULL
  
  expect_error(
    analyze_macrophage_profile(
      expression = expr,
      clusters = cluster_labels,
      ontology = test_ontology
    ),
    "gene names as rownames"
  )
  
  expr <- test_log
  colnames(expr) <- NULL
  
  expect_error(
    analyze_macrophage_profile(
      expression = expr,
      clusters = cluster_labels,
      ontology = test_ontology
    ),
    "cell names as colnames"
  )
})


test_that("analyze_macrophage_profile validates cluster assignments", {
  expect_error(
    analyze_macrophage_profile(
      expression = test_log,
      clusters = c("A", "B"),
      ontology = test_ontology
    ),
    "one label for each cell"
  )
  
  clusters <- cluster_labels
  clusters[1] <- NA
  
  expect_error(
    analyze_macrophage_profile(
      expression = test_log,
      clusters = clusters,
      ontology = test_ontology
    ),
    "clusters must not contain NA"
  )
})


test_that("analyze_macrophage_profile validates ontology structure", {
  incomplete_ontology <- test_ontology[
    ,
    setdiff(colnames(test_ontology), "Weight")
  ]
  
  expect_error(
    analyze_macrophage_profile(
      expression = test_log,
      clusters = cluster_labels,
      ontology = incomplete_ontology
    ),
    "Ontology is missing required columns"
  )
  
  identity_ontology <- test_ontology
  identity_ontology$Dimension[1] <- "Identity"
  
  expect_error(
    analyze_macrophage_profile(
      expression = test_log,
      clusters = cluster_labels,
      ontology = identity_ontology
    ),
    "must not contain Identity"
  )
})


test_that("analyze_macrophage_profile validates manual macrophage selection", {
  expect_error(
    analyze_macrophage_profile(
      expression = test_log,
      clusters = cluster_labels,
      ontology = test_ontology,
      detect_macrophages = FALSE
    ),
    "macrophage_clusters must be provided"
  )
  
  expect_error(
    analyze_macrophage_profile(
      expression = test_log,
      clusters = cluster_labels,
      ontology = test_ontology,
      detect_macrophages = FALSE,
      macrophage_clusters = "Nonexistent"
    ),
    "None of the provided macrophage_clusters"
  )
})


test_that("manual macrophage selection produces a complete framework result", {
  result <- analyze_macrophage_profile(
    expression = test_log,
    clusters = cluster_labels,
    ontology = test_ontology,
    detect_macrophages = FALSE,
    macrophage_clusters = "Cluster1",
    species = "Human",
    save_outputs = FALSE
  )
  
  expect_type(result, "list")
  expect_null(result$macrophage_detection)
  expect_equal(result$analyzed_clusters, "Cluster1")
  expect_equal(
    result$analyzed_cells,
    c("Cell_A", "Cell_B")
  )
  expect_false(is.null(result$profile))
  expect_false(is.null(result$similarity))
  expect_false(is.null(result$hierarchy))
  expect_false(is.null(result$annotations))
  expect_length(result$saved_files, 0)
})


test_that("manual macrophage selection preserves requested cluster order", {
  result <- analyze_macrophage_profile(
    expression = test_log,
    clusters = cluster_labels,
    ontology = test_ontology,
    detect_macrophages = FALSE,
    macrophage_clusters = c("Cluster2", "Cluster1"),
    species = "Human",
    save_outputs = FALSE
  )
  
  expect_equal(
    result$analyzed_clusters,
    c("Cluster2", "Cluster1")
  )
  expect_equal(
    result$analyzed_cells,
    c("Cell_A", "Cell_B", "Cell_C")
  )
})
