test_that("a single column name is required where one is declared", {
  expect_error(.oneName(c("a", "b"), "time.by"), "single non-empty")
  expect_error(.oneName(1, "time.by"), "single non-empty")
  expect_identical(.oneName("a", "time.by"), "a")
})

test_that("a count argument must be a non-negative whole number", {
  expect_error(.oneCount(-1, "min.timepoints"), "non-negative whole")
  expect_error(.oneCount(1.5, "min.timepoints"), "non-negative whole")
  expect_error(.oneCount(c(1, 2), "min.timepoints"), "non-negative whole")
  expect_identical(.oneCount(3, "min.timepoints"), 3L)
})

test_that("a factor is flattened and a non-atomic column is refused", {
  expect_identical(.asPlain(factor(c("b", "a")), "grp"), c("b", "a"))
  expect_error(.asPlain(list(1, 2), "grp"), "cannot describe a sample")
  expect_error(.asPlain(matrix(1:4, 2), "grp"), "cannot describe a sample")
})

test_that("a factor column resolves to its labels, not its codes", {
  d <- .toyBulk()
  d$subject <- factor(d$subject)
  tr <- .toyCombine(d)
  expect_identical(as.character(SummarizedExperiment::colData(tr)$subject),
                   c("A", "B", "A", "B"))
  expect_identical(rownames(tr)[1L], "A|CASSL")
})

test_that("trajectoryDesign reports what was declared and refuses other objects", {
  tr <- .toyCombine()
  d <- trajectoryDesign(tr)
  expect_identical(d$time, "day")
  expect_identical(d$depth, ".depth")
  expect_identical(d$block, ".block")
  expect_identical(d$groups, "subject")
  expect_true(is.na(d$floor))
  expect_error(trajectoryDesign(SummarizedExperiment::assay(tr)), "must be a")
})

test_that("flattening refuses a clone whose block holds no sample", {
  tr <- .toyTrajectorySet()
  rd <- SummarizedExperiment::rowData(tr)
  rd$subject[1L] <- "S2"
  SummarizedExperiment::rowData(tr) <- rd
  expect_error(.flattenTrajectories(tr), "no samples")
})

test_that("a trajectory set prints its design", {
  tr <- .toyCombine()
  out <- testthat::capture_messages(utils::capture.output(show(tr)))
  expect_match(out, "clone key", all = FALSE)
  expect_match(out, "trajectorySet/1", all = FALSE)
})
