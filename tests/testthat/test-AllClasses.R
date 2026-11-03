test_that("TrajectorySet validity rejects a negative count", {
  ts <- .toyTrajectorySet()
  cnt <- SummarizedExperiment::assay(ts, "count")
  cnt[1, 1] <- -1
  SummarizedExperiment::assay(ts, "count") <- cnt
  expect_error(validObject(ts), "sentinel")
})

test_that("TrajectorySet validity rejects NA counts", {
  ts <- .toyTrajectorySet()
  cnt <- SummarizedExperiment::assay(ts, "count")
  cnt[1, 1] <- NA
  SummarizedExperiment::assay(ts, "count") <- cnt
  expect_error(validObject(ts), "NA")
})

test_that("TrajectorySet validity names a missing design column", {
  ts <- .toyTrajectorySet()
  ts@timeVar <- "not_a_column"
  expect_error(validObject(ts), "not_a_column")
})

test_that("TrajectorySet validity rejects non-positive depth", {
  ts <- .toyTrajectorySet()
  SummarizedExperiment::colData(ts)$depth[2] <- 0
  expect_error(validObject(ts), "depth")
})

test_that("a well-formed TrajectorySet validates", {
  expect_true(validObject(.toyTrajectorySet()))
})

test_that("SternaFit validity requires beta rows on the simplex", {
  f <- .toySternaFit()
  f@beta[1, ] <- f@beta[1, ] * 2
  expect_error(validObject(f), "sum to 1")
})

test_that("SternaFit validity catches a K mismatch", {
  f <- .toySternaFit()
  f@K <- 99L
  expect_error(validObject(f), "K is 99")
})
