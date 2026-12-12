
make_diagnostic_test_data <- function() {
  ontology <- data.frame(
    Program = c("Program_A", "Program_A",
                "Program_B", "Program_B"),
    Gene = c("GeneA", "GeneB", "GeneC", "GeneD"),
    Weight = c(1, 1, 1, 1),
    stringsAsFactors = FALSE
  )
  
  expression <- matrix(
    c(
      10, 10, 10, 0,
      5,  5,  0, 0,
      10,  0, 10, 0,
      5,  0,  5, 0
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(
      c("GeneA", "GeneB", "GeneC", "GeneD"),
      paste0("Cell", 1:4)
    )
  )
  
  list(
    expression = expression,
    ontology = ontology,
    clusters = c("A", "A", "B", "B")
  )
}


test_that("cell coherence diagnostics summarize programs by cluster", {
  data <- make_diagnostic_test_data()
  
  result <- calculate_cell_coherence_diagnostics(
    expression = data$expression,
    ontology = data$ontology,
    clusters = data$clusters
  )
  
  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 4)
  expect_true(all(c(
    "Program",
    "Cluster",
    "MedianCoherence",
    "IQRCoherence",
    "MedianGenesObserved",
    "IQRGenesObserved",
    "CoherenceEligibleFraction",
    "CellsWithCoherence",
    "TotalCells"
  ) %in% colnames(result)))
  
  expect_equal(
    unique(result$Program),
    c("Program_A", "Program_B")
  )
  
  expect_true(all(result$TotalCells == 2))
})


test_that("cell coherence diagnostics handle cells with insufficient observed genes", {
  data <- make_diagnostic_test_data()
  
  result <- calculate_cell_coherence_diagnostics(
    expression = data$expression,
    ontology = data$ontology,
    clusters = data$clusters
  )
  
  row <- result[
    result$Program == "Program_B" &
      result$Cluster == "A",
  ]
  
  expect_equal(row$CellsWithCoherence, 1)
  expect_equal(row$CoherenceEligibleFraction, 0.5)
})


test_that("cell coherence diagnostics retain clusters with no eligible cells", {
  data <- make_diagnostic_test_data()
  data$expression[
    c("GeneC", "GeneD"),
    c("Cell3", "Cell4")
  ] <- 0
  result <- calculate_cell_coherence_diagnostics(
    expression = data$expression,
    ontology = data$ontology,
    clusters = data$clusters
  )
  
  row <- result[
    result$Program == "Program_B" &
      result$Cluster == "B",
  ]
  
  expect_equal(row$CellsWithCoherence, 0)
  expect_equal(row$CoherenceEligibleFraction, 0)
  expect_true(is.na(row$MedianCoherence))
})


test_that("cell coherence diagnostics skip programs with fewer than two available genes", {
  data <- make_diagnostic_test_data()
  
  data$expression <- data$expression[
    rownames(data$expression) != "GeneD",
    ,
    drop = FALSE
  ]
  
  result <- calculate_cell_coherence_diagnostics(
    expression = data$expression,
    ontology = data$ontology,
    clusters = data$clusters
  )
  
  expect_true(all(result$Program == "Program_A"))
})

test_that("program coherence validates its inputs", {
  
  expression <- matrix(
    c(10, 5, 8, 4),
    nrow = 2,
    dimnames = list(
      c("GeneA", "GeneB"),
      c("Cell1", "Cell2")
    )
  )
  
  ontology <- data.frame(
    Program = c("Program_A", "Program_A"),
    Gene = c("GeneA", "GeneB"),
    Weight = c(1, 1)
  )
  
  # Invalid expression
  expect_error(
    calculate_program_coherence(
      expression = data.frame(GeneA = 1, GeneB = 2),
      ontology = ontology
    ),
    "expression must be a matrix"
  )
  
  # Missing gene names
  expression_no_names <- expression
  rownames(expression_no_names) <- NULL
  
  expect_error(
    calculate_program_coherence(
      expression_no_names,
      ontology = ontology
    ),
    "gene names as rownames"
  )
  
  # Missing ontology columns
  expect_error(
    calculate_program_coherence(
      expression,
      ontology = data.frame(Gene = c("GeneA", "GeneB"))
    ),
    "missing required columns"
  )
  
  # No ontology genes in expression
  expect_error(
    calculate_program_coherence(
      expression,
      ontology = data.frame(
        Program = c("Program_A", "Program_A"),
        Gene = c("OtherA", "OtherB"),
        Weight = c(1, 1)
      )
    ),
    "No ontology genes found"
  )
  
  # Zero library size
  zero_expression <- expression
  zero_expression[, "Cell2"] <- 0
  
  expect_error(
    calculate_program_coherence(
      zero_expression,
      ontology = ontology
    ),
    "positive library size"
  )
})


test_that("program coherence skips programs with fewer than two available genes", {
  
  expression <- matrix(
    c(10, 5),
    nrow = 1,
    dimnames = list("GeneA", c("Cell1", "Cell2"))
  )
  
  ontology <- data.frame(
    Program = c("Program_A", "Program_A"),
    Gene = c("GeneA", "GeneB"),
    Weight = c(1, 1)
  )
  
  coherence <- calculate_program_coherence(
    expression,
    ontology = ontology
  )
  
  expect_true(all(is.na(coherence["Program_A", ])))
})

test_that("cluster coherence summary validates its inputs", {
  
  cell_coherence <- matrix(
    c(0.8, 0.6, 0.7, 0.9),
    nrow = 2,
    dimnames = list(
      c("Program_A", "Program_B"),
      c("Cell1", "Cell2")
    )
  )
  
  # Invalid coherence input
  expect_error(
    summarize_cluster_coherence(
      cell_coherence = as.data.frame(cell_coherence),
      cluster_labels = c("A", "B")
    ),
    "cell_coherence must be a matrix"
  )
  
  # Mismatched number of cluster labels
  expect_error(
    summarize_cluster_coherence(
      cell_coherence = cell_coherence,
      cluster_labels = "A"
    ),
    "one label for each cell"
  )
})
