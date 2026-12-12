
make_cluster_test_sce <- function(include_clusters = TRUE) {
  cells <- paste0("Cell", 1:6)
  
  expression <- matrix(
    1:24,
    nrow = 4,
    dimnames = list(
      paste0("Gene", 1:4),
      cells
    )
  )
  
  if (include_clusters) {
    cd <- S4Vectors::DataFrame(
      seurat_clusters = rep(c("A", "B", "C"), each = 2),
      row.names = cells
    )
  } else {
    cd <- S4Vectors::DataFrame(row.names = cells)
  }
  
  SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = expression),
    colData = cd
  )
}


test_that(".extract_sce_clusters extracts cluster assignments from metadata", {
  sce <- make_cluster_test_sce()
  cells <- colnames(sce)
  
  result <- MacrophageFramework:::.extract_sce_clusters(
    object = sce,
    cells = cells
  )
  
  expect_equal(
    unname(result),
    rep(c("A", "B", "C"), each = 2)
  )
  expect_equal(names(result), cells)
})


test_that(".extract_sce_clusters supports explicit unnamed assignments", {
  sce <- make_cluster_test_sce()
  cells <- colnames(sce)
  supplied <- rep(c("A", "B", "C"), each = 2)
  
  result <- MacrophageFramework:::.extract_sce_clusters(
    object = sce,
    cells = cells,
    clusters = supplied
  )
  
  expect_equal(unname(result), supplied)
  expect_equal(names(result), cells)
})


test_that(".extract_sce_clusters aligns named assignments to analyzed cells", {
  sce <- make_cluster_test_sce()
  
  cells <- c("Cell4", "Cell1", "Cell6")
  supplied <- c(
    Cell6 = "C",
    Cell2 = "A",
    Cell4 = "B",
    Cell1 = "A",
    Cell5 = "C",
    Cell3 = "B"
  )
  
  result <- MacrophageFramework:::.extract_sce_clusters(
    object = sce,
    cells = cells,
    clusters = supplied
  )
  
  expect_equal(names(result), cells)
  expect_equal(unname(result), c("B", "A", "C"))
})


test_that(".extract_sce_clusters rejects unsupported objects", {
  expect_error(
    MacrophageFramework:::.extract_sce_clusters(
      object = matrix(1:4, nrow = 2),
      cells = c("Cell1", "Cell2")
    ),
    "object must be a SingleCellExperiment object"
  )
})


test_that(".extract_sce_clusters requires assignments when metadata is absent", {
  sce <- make_cluster_test_sce(include_clusters = FALSE)
  
  expect_error(
    MacrophageFramework:::.extract_sce_clusters(
      object = sce,
      cells = colnames(sce)
    ),
    "Cluster assignments were not provided"
  )
})


test_that(".extract_sce_clusters rejects unnamed vectors of incorrect length", {
  sce <- make_cluster_test_sce()
  
  expect_error(
    MacrophageFramework:::.extract_sce_clusters(
      object = sce,
      cells = colnames(sce),
      clusters = c("A", "B")
    ),
    "one label for each cell"
  )
})


test_that(".extract_sce_clusters rejects duplicated cell names", {
  sce <- make_cluster_test_sce()
  
  supplied <- setNames(
    rep(c("A", "B"), 3),
    c("Cell1", "Cell1", "Cell3", "Cell4", "Cell5", "Cell6")
  )
  
  expect_error(
    MacrophageFramework:::.extract_sce_clusters(
      object = sce,
      cells = colnames(sce),
      clusters = supplied
    ),
    "duplicated cell names"
  )
})


test_that(".extract_sce_clusters rejects missing analyzed cells", {
  sce <- make_cluster_test_sce()
  
  supplied <- c(
    Cell1 = "A",
    Cell2 = "A",
    Cell3 = "B"
  )
  
  expect_error(
    MacrophageFramework:::.extract_sce_clusters(
      object = sce,
      cells = colnames(sce),
      clusters = supplied
    ),
    "does not contain all analyzed cells"
  )
})


test_that(".extract_sce_clusters checks consistency with metadata", {
  sce <- make_cluster_test_sce()
  
  supplied <- setNames(
    c("B", "B", "A", "A", "C", "C"),
    colnames(sce)
  )
  
  expect_error(
    MacrophageFramework:::.extract_sce_clusters(
      object = sce,
      cells = colnames(sce),
      clusters = supplied
    ),
    "does not match column"
  )
})


test_that(".extract_sce_clusters rejects missing cluster assignments", {
  sce <- make_cluster_test_sce(include_clusters = FALSE)
  
  supplied <- setNames(
    c("A", "A", NA, "B", "C", "C"),
    colnames(sce)
  )
  
  expect_error(
    MacrophageFramework:::.extract_sce_clusters(
      object = sce,
      cells = colnames(sce),
      clusters = supplied
    ),
    "missing cluster assignments"
  )
})
