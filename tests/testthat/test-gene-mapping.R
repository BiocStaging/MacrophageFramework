test_that("gene mapping resolves exact and case-insensitive matches", {
  
  ontology <- data.frame(
    Gene = c("SPP1", "CD68", "TREM2"),
    Program = c("A", "A", "B"),
    Weight = c(1, 1, 1)
  )
  
  expression_genes <- c("SPP1", "cd68", "TREM2")
  
  result <- .resolve_ontology_genes(
    ontology = ontology,
    expression_genes = expression_genes,
    species = "Human"
  )
  
  expect_equal(
    result$ontology$Gene,
    c("SPP1", "cd68", "TREM2")
  )
  
  expect_equal(
    result$diagnostics$Status,
    c("exact", "resolved", "exact")
  )
})


test_that("gene mapping resolves explicit mouse orthologs", {
  
  ontology <- data.frame(
    Gene = c("FCGR1A", "ADGRE1"),
    Program = c("A", "B"),
    Weight = c(1, 1)
  )
  
  result <- .resolve_ontology_genes(
    ontology = ontology,
    expression_genes = c("Fcgr1", "Emr1"),
    species = "Mouse"
  )
  
  expect_equal(
    result$ontology$Gene,
    c("Fcgr1", "Emr1")
  )
  
  expect_equal(
    result$diagnostics$Status,
    c("resolved", "resolved")
  )
})


test_that("gene mapping leaves unresolved genes out of the ontology", {
  
  ontology <- data.frame(
    Gene = c("SPP1", "UNKNOWN1", "UNKNOWN2"),
    Program = c("A", "A", "B"),
    Weight = c(1, 1, 1)
  )
  
  result <- .resolve_ontology_genes(
    ontology = ontology,
    expression_genes = "SPP1",
    species = "Human"
  )
  
  expect_equal(
    result$ontology$Gene,
    "SPP1"
  )
  
  expect_equal(
    result$diagnostics$Status,
    c("exact", "unresolved", "unresolved")
  )
  
  expect_true(
    all(is.na(result$diagnostics$Resolved_gene[-1]))
  )
})


test_that("gene mapping leaves ambiguous case-insensitive matches unresolved", {
  
  ontology <- data.frame(
    Gene = "CD68",
    Program = "A",
    Weight = 1
  )
  
  result <- .resolve_ontology_genes(
    ontology = ontology,
    expression_genes = c("cd68", "Cd68"),
    species = "Human"
  )
  
  expect_equal(
    result$diagnostics$Status,
    "unresolved"
  )
  
  expect_equal(
    nrow(result$ontology),
    0
  )
})

test_that("mouse ortholog mapping is species-specific", {
  
  ontology <- data.frame(
    Gene = "FCGR1A",
    Program = "A",
    Weight = 1
  )
  
  result <- .resolve_ontology_genes(
    ontology = ontology,
    expression_genes = "Fcgr1",
    species = "Human"
  )
  
  expect_equal(
    result$diagnostics$Status,
    "unresolved"
  )
})
