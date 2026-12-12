
make_expression_sce <- function(
    rownames = TRUE,
    colnames = TRUE
) {
  expression <- matrix(
    1:12,
    nrow = 3,
    ncol = 4
  )
  
  if (rownames) {
    base::rownames(expression) <- c("GeneA", "GeneB", "GeneC")
  }
  
  if (colnames) {
    base::colnames(expression) <- paste0("Cell", 1:4)
  }
  
  SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = expression)
  )
}


test_that(".extract_sce_expression extracts the requested assay", {
  sce <- make_expression_sce()
  
  result <- MacrophageFramework:::.extract_sce_expression(sce)
  
  expect_equal(result, SummarizedExperiment::assay(sce, "counts"))
})


test_that(".extract_sce_expression rejects unsupported objects", {
  expect_error(
    MacrophageFramework:::.extract_sce_expression(matrix(1:4, nrow = 2)),
    "object must be a SingleCellExperiment object"
  )
})


test_that(".extract_sce_expression rejects missing assays", {
  sce <- make_expression_sce()
  
  expect_error(
    MacrophageFramework:::.extract_sce_expression(
      sce,
      assay = "normalized"
    ),
    "Assay 'normalized' was not found"
  )
})


test_that(".extract_sce_expression requires gene names", {
  sce <- make_expression_sce(rownames = FALSE)
  
  expect_error(
    MacrophageFramework:::.extract_sce_expression(sce),
    "gene names as rownames"
  )
})


test_that(".extract_sce_expression requires cell names", {
  sce <- make_expression_sce(colnames = FALSE)
  
  expect_error(
    MacrophageFramework:::.extract_sce_expression(sce),
    "cell names as colnames"
  )
})
