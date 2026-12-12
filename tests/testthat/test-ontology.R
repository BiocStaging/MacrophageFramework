test_that("ontology loads correctly", {

  ontology <- load_ontology()

  expect_true(is.data.frame(ontology))

  expect_equal(
    nrow(ontology),
    36
  )

  expect_true(
    all(
      c(
        "Dimension",
        "Program",
        "Gene",
        "Weight",
        "Program.specificity",
        "Context.dependence"
      ) %in% colnames(ontology)
    )
  )

  expect_true(
    all(ontology$Weight > 0)
  )

  expect_true(
    all(!is.na(ontology$Program))
  )

})

test_that("ontology loading rejects unavailable versions", {
  
  expect_error(
    load_ontology(version = "v99.9"),
    "Ontology version 'v99.9' was not found"
  )
  
})
