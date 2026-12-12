
test_that(".extract_seurat_expression validates the input object", {
  expect_error(
    MacrophageFramework:::.extract_seurat_expression(
      matrix(1:4, nrow = 2)
    ),
    "object must be a Seurat object"
  )
})

test_that(".extract_seurat_expression validates the assay", {
  counts <- Matrix::Matrix(
    matrix(
      1:12,
      nrow = 3,
      dimnames = list(
        c("GeneA", "GeneB", "GeneC"),
        paste0("Cell", 1:4)
      )
    ),
    sparse = TRUE
  )
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  
  expect_error(
    MacrophageFramework:::.extract_seurat_expression(
      seu,
      assay = "ADT"
    ),
    "Assay 'ADT' was not found"
  )
})

test_that(".extract_seurat_expression automatically selects counts", {
  counts <- Matrix::Matrix(
    matrix(
      1:12,
      nrow = 3,
      dimnames = list(
        c("GeneA", "GeneB", "GeneC"),
        paste0("Cell", 1:4)
      )
    ),
    sparse = TRUE
  )
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  
  result <- MacrophageFramework:::.extract_seurat_expression(seu)
  
  expect_equal(as.matrix(result), as.matrix(counts))
})

test_that(".extract_seurat_expression supports explicit data layer", {
  counts <- Matrix::Matrix(
    matrix(
      1:12,
      nrow = 3,
      dimnames = list(
        c("GeneA", "GeneB", "GeneC"),
        paste0("Cell", 1:4)
      )
    ),
    sparse = TRUE
  )
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  
  result <- MacrophageFramework:::.extract_seurat_expression(
    seu,
    layer = "data"
  )
  
  expected <- SeuratObject::LayerData(
    seu[["RNA"]],
    layer = "data"
  )
  
  expect_equal(result, expected)
})

test_that(".extract_seurat_expression reports missing layers", {
  counts <- Matrix::Matrix(
    matrix(
      1:12,
      nrow = 3,
      dimnames = list(
        c("GeneA", "GeneB", "GeneC"),
        paste0("Cell", 1:4)
      )
    ),
    sparse = TRUE
  )
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  
  expect_error(
    MacrophageFramework:::.extract_seurat_expression(
      seu,
      layer = "normalized"
    ),
    "Layer 'normalized' was not found"
  )
})


test_that(".extract_seurat_expression combines multiple layers using common genes", {
  counts1 <- Matrix::Matrix(
    matrix(
      1:9, nrow = 3,
      dimnames = list(
        c("GeneA", "GeneB", "GeneC"),
        c("Cell1", "Cell2", "Cell3")
      )
    ),
    sparse = TRUE
  )
  
  counts2 <- Matrix::Matrix(
    matrix(
      10:18, nrow = 3,
      dimnames = list(
        c("GeneB", "GeneC", "GeneD"),
        c("Cell4", "Cell5", "Cell6")
      )
    ),
    sparse = TRUE
  )
  
  assay_multi <- SeuratObject::CreateAssay5Object(
    counts = list(
      batch1 = counts1,
      batch2 = counts2
    )
  )
  
  seu_multi <- Seurat::CreateSeuratObject(
    counts = assay_multi
  )
  
  result <- MacrophageFramework:::.extract_seurat_expression(
    seu_multi,
    assay = "RNA"
  )
  
  expect_equal(rownames(result), c("GeneB", "GeneC"))
  expect_equal(
    colnames(result),
    paste0("Cell", 1:6)
  )
  expect_equal(dim(result), c(2, 6))
  
  expected <- cbind(
    counts1[c("GeneB", "GeneC"), , drop = FALSE],
    counts2[c("GeneB", "GeneC"), , drop = FALSE]
  )
  
  expect_equal(as.matrix(result), as.matrix(expected))
})

test_that(".extract_seurat_expression errors when layers have no common genes", {
  counts1 <- Matrix::Matrix(
    matrix(
      1:6, nrow = 2,
      dimnames = list(
        c("GeneA", "GeneB"),
        c("Cell1", "Cell2", "Cell3")
      )
    ),
    sparse = TRUE
  )
  
  counts2 <- Matrix::Matrix(
    matrix(
      7:12, nrow = 2,
      dimnames = list(
        c("GeneC", "GeneD"),
        c("Cell4", "Cell5", "Cell6")
      )
    ),
    sparse = TRUE
  )
  
  assay_multi <- SeuratObject::CreateAssay5Object(
    counts = list(
      batch1 = counts1,
      batch2 = counts2
    )
  )
  
  seu_multi <- Seurat::CreateSeuratObject(
    counts = assay_multi
  )
  
  expect_error(
    MacrophageFramework:::.extract_seurat_expression(
      seu_multi,
      assay = "RNA"
    ),
    "No common genes found across expression layers"
  )
})
