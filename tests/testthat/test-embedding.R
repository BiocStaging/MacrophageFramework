
# Helper for synthetic Seurat objects with dimensional reductions
make_embedding_seurat <- function(reductions = list()) {
  
  cells <- paste0("Cell", seq_len(4))
  
  counts <- Matrix::Matrix(
    matrix(
      1:20,
      nrow = 5,
      dimnames = list(
        paste0("Gene", seq_len(5)),
        cells
      )
    ),
    sparse = TRUE
  )
  
  object <- SeuratObject::CreateSeuratObject(counts = counts)
  
  for (reduction_name in names(reductions)) {
    embeddings <- reductions[[reduction_name]]
    
    object[[reduction_name]] <-
      SeuratObject::CreateDimReducObject(
        embeddings = embeddings,
        key = paste0(
          toupper(gsub("[^[:alnum:]]", "", reduction_name)),
          "_"
        ),
        assay = "RNA"
      )
  }
  
  object
}


# Helper for synthetic SingleCellExperiment objects
make_embedding_sce <- function(reductions = list()) {
  
  cells <- paste0("Cell", seq_len(4))
  
  counts <- Matrix::Matrix(
    matrix(
      1:20,
      nrow = 5,
      dimnames = list(
        paste0("Gene", seq_len(5)),
        cells
      )
    ),
    sparse = TRUE
  )
  
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts)
  )
  
  for (reduction_name in names(reductions)) {
    SingleCellExperiment::reducedDim(sce, reduction_name) <-
      reductions[[reduction_name]]
  }
  
  sce
}


# Common synthetic embeddings
embedding_umap <- matrix(
  1:12,
  nrow = 4,
  dimnames = list(
    paste0("Cell", seq_len(4)),
    c("UMAP_1", "UMAP_2", "UMAP_3")
  )
)

embedding_tsne <- matrix(
  21:32,
  nrow = 4,
  dimnames = list(
    paste0("Cell", seq_len(4)),
    c("tSNE_1", "tSNE_2", "tSNE_3")
  )
)

embedding_pca <- matrix(
  41:52,
  nrow = 4,
  dimnames = list(
    paste0("Cell", seq_len(4)),
    c("PC_1", "PC_2", "PC_3")
  )
)


test_that(".get_embedding selects UMAP with highest automatic priority", {
  
  object <- make_embedding_seurat(
    list(
      pca = embedding_pca,
      tsne = embedding_tsne,
      umap = embedding_umap
    )
  )
  
  result <- MacrophageFramework:::.get_embedding(object)
  
  expect_equal(result, embedding_umap[, 1:2, drop = FALSE])
  expect_equal(ncol(result), 2)
})


test_that(".get_embedding falls back to t-SNE when UMAP is absent", {
  
  object <- make_embedding_seurat(
    list(tsne = embedding_tsne)
  )
  
  result <- MacrophageFramework:::.get_embedding(object)
  
  expect_equal(
    unname(result),
    unname(embedding_tsne[, 1:2, drop = FALSE])
  )
  expect_equal(rownames(result), rownames(embedding_tsne))
  expect_equal(ncol(result), 2)
})


test_that(".get_embedding falls back to PCA when UMAP and t-SNE are absent", {
  
  object <- make_embedding_sce(
    list(PCA = embedding_pca)
  )
  
  result <- MacrophageFramework:::.get_embedding(object)
  
  expect_equal(result, embedding_pca[, 1:2, drop = FALSE])
})


test_that(".get_embedding supports SingleCellExperiment objects", {
  
  object <- make_embedding_sce(
    list(UMAP = embedding_umap)
  )
  
  result <- MacrophageFramework:::.get_embedding(object)
  
  expect_equal(result, embedding_umap[, 1:2, drop = FALSE])
})


test_that(".get_embedding supports explicit reduction selection", {
  
  object <- make_embedding_sce(
    list(
      UMAP = embedding_umap,
      tSNE = embedding_tsne
    )
  )
  
  result <- MacrophageFramework:::.get_embedding(
    object,
    reduction = "t-SNE"
  )
  
  expect_equal(result, embedding_tsne[, 1:2, drop = FALSE])
})


test_that(".get_embedding normalizes reduction names", {
  
  object <- make_embedding_seurat(
    list(tSNE = embedding_tsne)
  )
  
  result <- MacrophageFramework:::.get_embedding(
    object,
    reduction = "TSNE"
  )
  
  expect_equal(
    unname(result),
    unname(embedding_tsne[, 1:2, drop = FALSE])
  )
  expect_equal(rownames(result), rownames(embedding_tsne))
  expect_equal(ncol(result), 2)
})


test_that(".get_embedding rejects unsupported object types", {
  
  expect_error(
    MacrophageFramework:::.get_embedding(matrix(1:4, nrow = 2)),
    "Seurat or SingleCellExperiment"
  )
})


test_that(".get_embedding reports missing reductions", {
  
  object <- make_embedding_sce()
  
  expect_error(
    MacrophageFramework:::.get_embedding(object),
    "No dimensional reductions"
  )
})


test_that(".get_embedding reports unavailable explicit reductions", {
  
  object <- make_embedding_sce(
    list(UMAP = embedding_umap)
  )
  
  expect_error(
    MacrophageFramework:::.get_embedding(
      object,
      reduction = "tSNE"
    ),
    "was not found"
  )
})


test_that(".get_embedding rejects unsupported automatic reductions", {
  
  object <- make_embedding_sce(
    list(diffmap = embedding_umap)
  )
  
  expect_error(
    MacrophageFramework:::.get_embedding(object),
    "No suitable dimensional reduction"
  )
})


test_that(".get_embedding rejects embeddings with fewer than two dimensions", {
  
  one_dimension <- matrix(
    1:4,
    ncol = 1,
    dimnames = list(
      paste0("Cell", seq_len(4)),
      "UMAP_1"
    )
  )
  
  object <- make_embedding_sce(
    list(UMAP = one_dimension)
  )
  
  expect_error(
    MacrophageFramework:::.get_embedding(object),
    "at least two dimensions"
  )
})
