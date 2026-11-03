.mergeFixture <- function(K = 5L, seed = 1L) {
  tr <- .hush(simulateTrajectories(n.group = 4L, n.clone = 20L, K = 3L,
                                   times = c(0, 30, 90, 180, 365), seed = seed))
  .hush(runSterna(tr, n.basis = K, lambda = 0.1, seed = seed))
}

test_that("the cut height has to be supplied", {
  fit <- .mergeFixture()
  expect_error(mergeBases(fit, method = "correlation"), "no default")
  expect_error(mergeBases(fit, method = "correlation", height = 0), "positive")
  expect_error(mergeBases(fit, method = "correlation", height = c(1, 2)), "one positive")
  expect_error(mergeBases("not a fit", method = "correlation", height = 1),
               "SternaFit")
})

test_that("merging reduces the components and keeps the weights on the simplex", {
  fit <- .mergeFixture()
  m <- .hush(mergeBases(fit, method = "correlation", height = 0.5))
  expect_lt(m@K, fit@K)
  expect_identical(m@K, ncol(m@beta))
  expect_equal(rowSums(m@beta), stats::setNames(rep(1, nrow(m@beta)),
                                                rownames(m@beta)))
  expect_gte(min(m@beta), 0)
  expect_identical(rownames(m@beta), rownames(fit@beta))
  ## Amplitude is untouched: merging redistributes shape, not size.
  expect_identical(m@scale, fit@scale)
  expect_true(methods::validObject(m))
  expect_identical(m@methodVersion, .methodVersion("merge.correlation"))
})

test_that("a merged basis is tabulated and interpolates inside its grid", {
  fit <- .mergeFixture()
  m <- .hush(mergeBases(fit, method = "correlation", height = 0.5, grid.size = 256L))
  expect_identical(m@basisSpec$type, "tabulated")
  expect_identical(m@basisSpec$source, "pspline")
  expect_length(m@basisSpec$times, 256L)
  expect_equal(dim(m@basisPar), c(m@K, 256L))

  ## On the grid itself, basisCurves returns the stored values exactly.
  on.grid <- basisCurves(m, times = m@basisSpec$times)
  expect_equal(unname(on.grid), unname(t(m@basisPar)), ignore_attr = TRUE)
  expect_equal(attr(on.grid, "times"), m@basisSpec$times)
  ## Between grid points it interpolates, and outside it refuses.
  expect_equal(dim(basisCurves(m, times = c(0, 100, 365))), c(3L, m@K))
  expect_error(basisCurves(m, times = 400), "outside the tabulated grid")
})

test_that("the merge error is the real change in the fitted trajectories", {
  fit <- .mergeFixture()
  m <- .hush(mergeBases(fit, method = "correlation", height = 0.5))
  err <- mergeError(m)
  expect_true(is.finite(err))
  expect_gt(err, 0)

  ## Recomputed independently of the merge, from the two fits' own
  ## accessors, so a bug in the bookkeeping cannot hide here.
  g <- m@basisSpec$times
  before <- (fit@scale * fit@beta) %*% t(basisCurves(fit, times = g))
  after <- (m@scale * m@beta) %*% t(basisCurves(m, times = g))
  expect_equal(max(abs(after - before)) / max(before), err)

  expect_error(mergeError(fit), "not been merged")
})

test_that("merging nothing changes nothing", {
  fit <- .mergeFixture()
  ## A height below every linkage distance leaves every component alone,
  ## so the trajectories must be untouched apart from tabulation.
  m <- .hush(mergeBases(fit, method = "correlation", height = 1e-9))
  expect_identical(m@K, fit@K)
  expect_lt(mergeError(m), 1e-12)
  expect_equal(unname(m@beta), unname(fit@beta))
})

test_that("clustering curves distorts less than clustering weight columns", {
  ## Measured, and the reason the rebuilt method exists. The published step
  ## clusters the weight COLUMNS and then averages the curves unweighted;
  ## two components used by the same clones are not thereby the same shape.
  fit <- .mergeFixture()
  pairs <- list(c(0.1, 0.1), c(0.5, 0.5), c(1, 1))
  worse <- 0L
  for (h in pairs) {
    a <- .hush(mergeBases(fit, method = "decomptcr", height = h[1L]))
    b <- .hush(mergeBases(fit, method = "correlation", height = h[2L]))
    if (identical(a@K, b@K) && mergeError(b) < mergeError(a)) worse <- worse + 1L
  }
  expect_gt(worse, 0L)
})

test_that("the published clustering is the published clustering", {
  ## An oracle for the decomptcr branch, built by hand from the notebook's
  ## own three steps rather than from this package's code: correlate the
  ## weight columns, take Euclidean distances between the rows of that
  ## matrix, average linkage, cut at the height.
  fit <- .mergeFixture()
  want <- stats::cutree(
    stats::hclust(stats::dist(stats::cor(fit@beta), method = "euclidean"),
                  method = "average"),
    h = 0.5
  )
  m <- .hush(mergeBases(fit, method = "decomptcr", height = 0.5))
  expect_identical(m@K, length(unique(want)))
  ## The kept component is the first of each cluster, as the notebook's
  ## clust[0] is, and the rest are dropped.
  expect_identical(lengths(m@timeMap$groups),
                   unname(lengths(split(seq_along(want), want))[
                     as.character(unique(want))]))
  expect_identical(m@methodVersion, .methodVersion("merge.decomptcr"))
})

test_that("merging refuses when there is nothing to merge", {
  tr <- .hush(simulateTrajectories(n.group = 3L, n.clone = 12L, K = 2L,
                                   times = c(0, 30, 90, 180), seed = 1L))
  one <- .hush(runSterna(tr, n.basis = 1L, lambda = 0.1, seed = 1L))
  expect_error(mergeBases(one, method = "correlation", height = 1),
               "nothing to merge")
})

test_that("a merged fit records how it was merged", {
  fit <- .mergeFixture()
  m <- .hush(mergeBases(fit, method = "decomptcr", height = 1))
  expect_identical(m@config$merge.method, "decomptcr")
  expect_identical(m@config$merge.height, 1)
  expect_equal(m@config$merge.error, mergeError(m))
  expect_identical(m@provenance$merge$extra, NULL)
  expect_identical(m@provenance$merge$config$height, 1)
  expect_identical(m@provenance$merge$K.before, fit@K)
  expect_identical(m@provenance$merge$K.after, m@K)
})
