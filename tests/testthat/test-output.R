
test_that("summarize_macrophage_profile returns a complete cluster summary", {
  summary <- summarize_macrophage_profile(
    result = test_output_result,
    clusters = cluster_labels
  )
  
  expect_s3_class(summary, "data.frame")
  expect_equal(nrow(summary), 2)
  expect_equal(summary$Cluster, c("Cluster1", "Cluster2"))
  expect_equal(summary$Cells, c(2L, 1L))
  
  expect_true(all(c(
    "Lineage",
    "FunctionalState",
    "ProfileLabel",
    "DominantFunctionalProgram"
  ) %in% colnames(summary)))
  
  expect_true(any(grepl("^Score_", colnames(summary))))
  expect_true(any(grepl("^Coverage_", colnames(summary))))
  expect_true(any(grepl("^Coherence_", colnames(summary))))
  
  expect_equal(
    summary$DominantFunctionalProgram,
    c("Lipid-associated", "Inflammatory")
  )
})

test_that("summarize_macrophage_profile handles missing cluster assignments", {
  summary <- summarize_macrophage_profile(
    result = test_output_result
  )
  
  expect_true(all(is.na(summary$Cells)))
})

test_that("summarize_macrophage_profile validates its input", {
  expect_error(
    summarize_macrophage_profile(NULL),
    "result must be the output"
  )
  
  incomplete_result <- test_output_result
  incomplete_result$profile <- NULL
  
  expect_error(
    summarize_macrophage_profile(incomplete_result),
    "complete macrophage profile"
  )
  
  incomplete_hierarchy <- test_output_result
  incomplete_hierarchy$hierarchy <- list()
  
  expect_error(
    summarize_macrophage_profile(incomplete_hierarchy),
    "Lineage.*Functional State"
  )
})

test_that("plot_macrophage_profile returns a ggplot object", {
  p <- plot_macrophage_profile(test_output_result)
  
  expect_s3_class(p, "ggplot")
})

test_that("plot_macrophage_profile validates its input", {
  expect_error(
    plot_macrophage_profile(NULL),
    "result must be the output"
  )
  
  incomplete_result <- list(profile = list())
  
  expect_error(
    plot_macrophage_profile(incomplete_result),
    "program scores"
  )
})

test_that("plot_macrophage_similarity returns a ggplot object", {
  p <- plot_macrophage_similarity(test_output_result)
  
  expect_s3_class(p, "ggplot")
})

test_that("plot_macrophage_similarity validates its input", {
  expect_error(
    plot_macrophage_similarity(NULL),
    "result must be the output"
  )
  
  incomplete_result <- list(similarity = NULL)
  
  expect_error(
    plot_macrophage_similarity(incomplete_result),
    "similarity matrix"
  )
})


test_that(".plot_heatmap returns and saves PNG and PDF files", {
  output_dir <- tempfile("heatmap_test_")
  dir.create(output_dir)
  
  test_matrix <- matrix(
    c(0.2, 0.5, 0.8, 0.4),
    nrow = 2,
    dimnames = list(
      c("Program_A", "Program_B"),
      c("Cluster1", "Cluster2")
    )
  )
  
  files <- MacrophageFramework:::.plot_heatmap(
    matrix = test_matrix,
    filename = "test_heatmap",
    title = "Test heatmap",
    output_dir = output_dir,
    limits = c(0, 1)
  )
  
  expect_length(files, 2)
  expect_true(all(file.exists(files)))
  expect_true(any(grepl("\\.png$", files)))
  expect_true(any(grepl("\\.pdf$", files)))
})

test_that(".plot_heatmap handles row z-score normalization", {
  output_dir <- tempfile("heatmap_zscore_")
  dir.create(output_dir)
  
  test_matrix <- matrix(
    c(1, 2, 3, 5, 5, 5),
    nrow = 2,
    dimnames = list(
      c("Variable", "Constant"),
      c("Cluster1", "Cluster2", "Cluster3")
    )
  )
  
  files <- MacrophageFramework:::.plot_heatmap(
    matrix = test_matrix,
    filename = "zscore_heatmap",
    title = "Z-score heatmap",
    output_dir = output_dir,
    zscore_rows = TRUE
  )
  
  expect_length(files, 2)
  expect_true(all(file.exists(files)))
})

test_that(".plot_heatmap handles NULL input", {
  output_dir <- tempfile("heatmap_null_")
  dir.create(output_dir)
  
  files <- MacrophageFramework:::.plot_heatmap(
    matrix = NULL,
    filename = "empty_heatmap",
    title = "Empty heatmap",
    output_dir = output_dir
  )
  
  expect_identical(files, character(0))
  expect_length(list.files(output_dir), 0)
})

test_that(".plot_heatmap handles custom midpoint and limits", {
  output_dir <- tempfile("heatmap_midpoint_")
  dir.create(output_dir)
  
  test_matrix <- matrix(
    c(-1, 0, 1, 0.5),
    nrow = 2,
    dimnames = list(
      c("Program_A", "Program_B"),
      c("Cluster1", "Cluster2")
    )
  )
  
  files <- MacrophageFramework:::.plot_heatmap(
    matrix = test_matrix,
    filename = "midpoint_heatmap",
    title = "Midpoint heatmap",
    output_dir = output_dir,
    limits = c(-1, 1),
    midpoint = 0
  )
  
  expect_length(files, 2)
  expect_true(all(file.exists(files)))
})


test_that(".save_framework_outputs exports tables and heatmaps without embedding", {
  output_dir <- tempfile("framework_output_")
  dir.create(output_dir)
  
  saved_files <- MacrophageFramework:::.save_framework_outputs(
    result = test_output_result,
    clusters = cluster_labels,
    output_dir = output_dir
  )
  
  expect_length(saved_files, 18)
  expect_true(all(file.exists(saved_files)))
  
  # Detector table: fallback when macrophage_detection is NULL
  detector_file <- file.path(
    output_dir,
    "01_macrophage_detector_clusters.csv"
  )
  
  detector_table <- read.csv(detector_file)
  
  expect_equal(
    detector_table$Cluster,
    c("Cluster1", "Cluster2")
  )
  expect_equal(
    detector_table$Status,
    c("included", "included")
  )
  
  # Framework annotations
  annotation_file <- file.path(
    output_dir,
    "02_framework_annotations.csv"
  )
  
  annotations <- read.csv(annotation_file)
  
  expect_equal(nrow(annotations), 2)
  expect_true("Full_annotation" %in% colnames(annotations))
  
  # Saved analysis result
  result_file <- file.path(
    output_dir,
    "MacrophageFramework_result.rds"
  )
  
  restored_result <- readRDS(result_file)
  
  expect_equal(
    restored_result$analyzed_clusters,
    test_output_result$analyzed_clusters
  )
  
  # No UMAP files should be generated without embedding
  expect_length(
    list.files(output_dir, pattern = "^1[0-2]_UMAP"),
    0
  )
  
  # Four heatmaps, each saved as PNG and PDF
  expect_length(
    list.files(output_dir, pattern = "^1[3-6]_heatmap"),
    8
  )
  
  unlink(output_dir, recursive = TRUE)
})


test_that(".save_framework_outputs exports UMAP figures when embedding is available", {
  output_dir <- tempfile("framework_umap_")
  dir.create(output_dir)
  
  test_embedding <- matrix(
    c(
      0, 0,
      1, 1,
      2, 0
    ),
    nrow = 3,
    ncol = 2,
    byrow = TRUE,
    dimnames = list(
      test_cells,
      c("UMAP_1", "UMAP_2")
    )
  )
  
  saved_files <- MacrophageFramework:::.save_framework_outputs(
    result = test_output_result,
    embedding = test_embedding,
    clusters = cluster_labels,
    output_dir = output_dir
  )
  
  expect_length(saved_files, 24)
  expect_true(all(file.exists(saved_files)))
  
  # Three UMAP visualizations, each in PNG and PDF
  umap_files <- list.files(
    output_dir,
    pattern = "^1[0-2]_UMAP"
  )
  
  expect_length(umap_files, 6)
  
  expect_true(any(grepl("10_UMAP_original_clusters\\.png$", umap_files)))
  expect_true(any(grepl("11_UMAP_macrophage_detector\\.pdf$", umap_files)))
  expect_true(any(grepl("12_UMAP_framework_annotation\\.png$", umap_files)))
  
  unlink(output_dir, recursive = TRUE)
})

test_that("plot_macrophage_umap returns a combined plot", {

  counts <- matrix(
    1,
    nrow = 3,
    ncol = length(test_cells),
    dimnames = list(
      c("GeneA", "GeneB", "GeneC"),
      test_cells
    )
  )

  object <- SeuratObject::CreateSeuratObject(counts = counts)

  embeddings <- matrix(
    c(0, 0, 1, 1, 2, 0),
    nrow = length(test_cells),
    ncol = 2,
    byrow = TRUE,
    dimnames = list(test_cells, c("UMAP_1", "UMAP_2"))
  )

  object[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embeddings,
    key = "UMAP_",
    assay = "RNA"
  )

  p <- plot_macrophage_umap(
    result = test_output_result,
    object = object,
    clusters = cluster_labels,
    cell_names = test_cells
  )

  expect_true(inherits(p, "patchwork"))
})


test_that("plot_macrophage_umap validates its inputs", {

  expect_error(
    plot_macrophage_umap(
      result = NULL,
      object = NULL,
      clusters = cluster_labels,
      cell_names = test_cells
    ),
    "result must be the output"
  )
})
