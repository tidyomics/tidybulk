library(SummarizedExperiment)
library(airway)

test_that("identify_abundant_per_category adds .abundant and respects thresholds", {
  data(airway)
  se <- airway

  expect_warning(
    se_abundant_10 <- tidybulk::identify_abundant_per_category(se, minimum_counts = 10),
    "Neither formula_design and design provided"
  )
  expect_true(".abundant" %in% colnames(rowData(se_abundant_10)))
  expect_type(rowData(se_abundant_10)$.abundant, "logical")
  expect_length(rowData(se_abundant_10)$.abundant, nrow(se))

  se_abundant_100 <- suppressWarnings(
    tidybulk::identify_abundant_per_category(se, minimum_counts = 100)
  )
  expect_true(
    sum(rowData(se_abundant_100)$.abundant) <= sum(rowData(se_abundant_10)$.abundant)
  )
})

test_that("identify_abundant_per_category works with formula_design and minimum_count_per_million", {
  data(airway)
  se <- airway

  se_cpm10 <- tidybulk::identify_abundant_per_category(
    se,
    formula_design = ~ dex,
    minimum_count_per_million = 10
  )
  se_cpm100 <- tidybulk::identify_abundant_per_category(
    se,
    formula_design = ~ dex,
    minimum_count_per_million = 100
  )
  expect_true(
    sum(rowData(se_cpm100)$.abundant) <= sum(rowData(se_cpm10)$.abundant)
  )

  # minimum_count_per_million overrides minimum_counts
  expect_message(
    se_both <- tidybulk::identify_abundant_per_category(
      se,
      formula_design = ~ dex,
      minimum_counts = 100,
      minimum_count_per_million = 100
    ),
    "minimum_count_per_million"
  )
  expect_equal(
    sum(rowData(se_both)$.abundant),
    sum(rowData(se_cpm100)$.abundant)
  )
})

test_that("identify_abundant_per_category works with design and minimum_category", {
  data(airway)
  se <- airway
  design <- model.matrix(~ 0 + dex, data = colData(se))

  se_cat1 <- tidybulk::identify_abundant_per_category(
    se,
    design = design,
    minimum_counts = 10,
    minimum_category = 1
  )
  se_cat2 <- tidybulk::identify_abundant_per_category(
    se,
    design = design,
    minimum_counts = 10,
    minimum_category = 2
  )
  expect_true(
    sum(rowData(se_cat2)$.abundant) <= sum(rowData(se_cat1)$.abundant)
  )
})

test_that("keep_abundant_per_category filters to abundant features", {
  data(airway)
  se <- airway

  se_keep_10 <- tidybulk::keep_abundant_per_category(
    se,
    formula_design = ~ dex,
    minimum_counts = 10
  )
  se_keep_100 <- tidybulk::keep_abundant_per_category(
    se,
    formula_design = ~ dex,
    minimum_counts = 100
  )
  expect_true(nrow(se_keep_100) <= nrow(se_keep_10))
  expect_true(nrow(se_keep_10) <= nrow(se))
  expect_true(all(rowData(se_keep_10)$.abundant))
})

test_that("identify_abundant_per_category validates parameters and design", {
  data(airway)
  se <- airway

  expect_error(
    tidybulk::identify_abundant_per_category(se, formula_design = ~ dex, minimum_counts = -1),
    "minimum_counts"
  )
  expect_error(
    tidybulk::identify_abundant_per_category(se, formula_design = ~ dex, minimum_proportion = 1.5),
    "minimum_proportion"
  )

  # Non-categorical design should error unless coerce_design=TRUE
  design_cont <- model.matrix(~ as.numeric(dex), data = colData(se))
  expect_error(
    tidybulk::identify_abundant_per_category(se, design = design_cont, minimum_counts = 10),
    "design matrix"
  )
  expect_message(
    tidybulk::identify_abundant_per_category(
      se,
      design = design_cont,
      minimum_counts = 10,
      coerce_design = TRUE
    ),
    "coerce"
  )
})

test_that("identify_abundant_per_category force replaces existing .abundant", {
  data(airway)
  se <- airway
  se <- tidybulk::identify_abundant_per_category(se, formula_design = ~ dex, minimum_counts = 10)

  expect_message(
    se2 <- tidybulk::identify_abundant_per_category(
      se,
      formula_design = ~ dex,
      minimum_counts = 100
    ),
    "already exists"
  )
  expect_equal(sum(rowData(se2)$.abundant), sum(rowData(se)$.abundant))

  expect_message(
    se3 <- tidybulk::identify_abundant_per_category(
      se,
      formula_design = ~ dex,
      minimum_counts = 100,
      force = TRUE
    ),
    "force=TRUE"
  )
  expect_true(sum(rowData(se3)$.abundant) <= sum(rowData(se)$.abundant))
})

test_that("identify_abundant_per_category ignores missing values within each category", {
  data(airway)
  se <- airway[1:2000, ]
  assay(se, "counts") <- as.matrix(assay(se, "counts"))
  ref <- tidybulk::identify_abundant_per_category(se, formula_design = ~ dex, minimum_counts = 10)

  # Not measured in two untreated samples: those samples are left out for these features only
  na_samples <- which(se$dex == "untrt")[1:2]
  se_na <- se
  assay(se_na, "counts")[1:500, na_samples] <- NA
  res <- tidybulk::identify_abundant_per_category(se_na, formula_design = ~ dex, minimum_counts = 10)
  expect_false(anyNA(rowData(res)$.abundant))

  # Same call as dropping those samples, for the features with NA
  sub <- tidybulk::identify_abundant_per_category(se[1:500, -na_samples], formula_design = ~ dex, minimum_counts = 10)
  expect_identical(rowData(res)$.abundant[1:500], rowData(sub)$.abundant)
  # Features without NA are unchanged
  expect_identical(rowData(res)$.abundant[-(1:500)], rowData(ref)$.abundant[-(1:500)])

  # A category where a feature is measured in no sample does not count
  se_none <- se
  assay(se_none, "counts")[1, se$dex == "untrt"] <- NA
  assay(se_none, "counts")[1, se$dex == "trt"] <- 1000L
  res_none <- tidybulk::identify_abundant_per_category(
    se_none, formula_design = ~ dex, minimum_counts = 10, minimum_category = 2
  )
  expect_false(rowData(res_none)$.abundant[1])
  res_one <- tidybulk::identify_abundant_per_category(
    se_none, formula_design = ~ dex, minimum_counts = 10, minimum_category = 1
  )
  expect_true(rowData(res_one)$.abundant[1])
})

test_that("identify_abundant_per_category computes CPM with missing values and a library_size column", {
  data(airway)
  se <- airway[1:2000, ]
  counts <- as.matrix(assay(se, "counts"))

  # Without NA the CPM filter matches edgeR::cpm on the column sums
  res <- tidybulk::identify_abundant_per_category(se, formula_design = ~ dex, minimum_count_per_million = 10)
  cpm <- edgeR::cpm(counts, lib.size = colSums(counts))
  expected <- apply(cpm >= 10, 1, function(x) any(tapply(x, se$dex, mean) >= 0.7))
  expect_identical(unname(rowData(res)$.abundant), unname(expected))

  # A library size column from colData is used instead of the column sums
  se$lib <- colSums(counts) * 2
  res_lib <- tidybulk::identify_abundant_per_category(
    se, formula_design = ~ dex, minimum_count_per_million = 10, library_size = "lib"
  )
  expected_lib <- apply(edgeR::cpm(counts, lib.size = se$lib) >= 10, 1,
                        function(x) any(tapply(x, se$dex, mean) >= 0.7))
  expect_identical(unname(rowData(res_lib)$.abundant), unname(expected_lib))
  expect_error(
    tidybulk::identify_abundant_per_category(
      se, formula_design = ~ dex, minimum_count_per_million = 10, library_size = "not_a_column"
    ),
    "library_size"
  )

  # NA counts no longer stop the CPM filter
  se_na <- se
  assay(se_na, "counts") <- counts
  assay(se_na, "counts")[1:100, 1] <- NA
  res_na <- tidybulk::identify_abundant_per_category(
    se_na, formula_design = ~ dex, minimum_count_per_million = 10, library_size = "lib"
  )
  expect_false(anyNA(rowData(res_na)$.abundant))

  # keep_abundant_per_category passes library_size on and drops no rows as NA
  kept <- tidybulk::keep_abundant_per_category(
    se_na, formula_design = ~ dex, minimum_count_per_million = 10, library_size = "lib"
  )
  expect_identical(nrow(kept), sum(rowData(res_na)$.abundant))
})
