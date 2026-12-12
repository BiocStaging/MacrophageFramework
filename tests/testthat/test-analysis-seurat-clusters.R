
make_cluster_test_seurat <- function() {
  counts <- Matrix::Matrix(
    matrix(
      1:24,
      nrow = 4,
      dimnames = list(
        paste0("Gene", 1:4),
        paste0("Cell", 1:6)
      )
    ),
    sparse = TRUE
  )
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  
  Seurat::Idents(seu) <- factor(
    c("A", "A", "B", "B", "C", "C"),
    levels = c("A", "B", "C")
  )
  
  seu
}


test_that(".extract_seurat_clusters extracts active identities", {
  seu <- make_cluster_test_seurat()
  
  result <- MacrophageFramework:::.extract_seurat_clusters(
    object = seu,
    cells = colnames(seu)
  )
  
  expect_equal(
    result,
    c("A", "A", "B", "B", "C", "C")
  )
})


test_that(".extract_seurat_clusters preserves requested cell order", {
  seu <- make_cluster_test_seurat()
  
  cells <- c("Cell5", "Cell1", "Cell4")
  
  result <- MacrophageFramework:::.extract_seurat_clusters(
    object = seu,
    cells = cells
  )
  
  expect_equal(result, c("C", "A", "B"))
})


test_that(".extract_seurat_clusters rejects missing identities", {
  seu <- make_cluster_test_seurat()
  
  expect_error(
    MacrophageFramework:::.extract_seurat_clusters(
      object = seu,
      cells = c("Cell1", "Cell2", "MissingCell")
    ),
    "missing cluster identities"
  )
})


test_that(".extract_seurat_clusters rejects unsupported objects", {
  expect_error(
    MacrophageFramework:::.extract_seurat_clusters(
      object = matrix(1:4, nrow = 2),
      cells = c("Cell1", "Cell2")
    )
  )
})
