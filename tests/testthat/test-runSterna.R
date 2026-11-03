test_that("lambda and seed must be supplied", {
  tr <- .toySim(K = 2L)
  expect_error(runSterna(tr, n.basis = 2L, seed = 1L), "lambda")
  expect_error(runSterna(tr, n.basis = 2L, lambda = 1), "seed")
  expect_error(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1.5),
               "whole number")
  expect_error(runSterna("not a set", n.basis = 2L, lambda = 1, seed = 1L),
               "TrajectorySet")
})

test_that("each engine takes its own settings and no others", {
  ## The faithful engine has no penalty, so lambda is an error there
  ## rather than an ignored argument. Its own behavior is covered in
  ## test-engine-decomptcr.R and test-decomptcr-fixture.R.
  tr <- .toySim(K = 2L)
  expect_error(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         engine = "decomptcr"),
               "does not apply")
  expect_error(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         control = decomptcrControl()),
               "sternaControl")
  ## Omitting control takes the engine's own defaults rather than the
  ## other engine's.
  expect_s3_class(sternaControl(), "sternaControl")
  expect_s3_class(decomptcrControl(), "decomptcrControl")
})

test_that("a fit is reproducible from its seed and sensitive to it", {
  tr <- .toySim(K = 2L)
  a <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 3L))
  b <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 3L))
  expect_equal(a@basisPar, b@basisPar)
  expect_equal(a@beta, b@beta)
  expect_equal(a@dispersion, b@dispersion)
  ## And the seed is not decoration: a different one is a different fit.
  cc <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 99L))
  expect_false(isTRUE(all.equal(a@convergence$objective,
                                cc@convergence$objective)))
})

test_that("a fit does not disturb the caller's random stream", {
  tr <- .toySim(K = 2L)
  set.seed(42)
  want <- stats::runif(3L)
  set.seed(42)
  invisible(.hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 7L)))
  expect_equal(stats::runif(3L), want)
})

test_that("the fitted object satisfies its own validity and carries provenance", {
  tr <- .toySim(K = 2L)
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 3L))
  expect_true(methods::validObject(fit))
  expect_identical(fit@engine, "sterna")
  expect_identical(fit@methodVersion, .methodVersion("fit.sterna"))
  expect_identical(fit@K, 2L)
  expect_equal(rownames(fit@beta), rownames(tr))
  expect_equal(rowSums(fit@beta), stats::setNames(rep(1, nrow(tr)), rownames(tr)))
  expect_true(all(fit@scale > 0))
  expect_gt(fit@dispersion, 0)
  expect_identical(fit@provenance$seed, 3L)
  expect_identical(fit@config$lambda, 0.1)
  expect_false(is.unsorted(fit@timeMap$peak))
  expect_message(show(fit), "SternaFit")
})

test_that("one component is a valid model, not a special case", {
  tr <- .toySim(K = 2L)
  fit <- .hush(runSterna(tr, n.basis = 1L, lambda = 0.1, seed = 3L))
  expect_identical(fit@K, 1L)
  expect_equal(unname(fit@beta[, 1L]), rep(1, nrow(tr)))
  expect_equal(max(basisCurves(fit, n = 512L)), 1)
})

test_that("more components than clones is refused", {
  tr <- .toySim(n.group = 2L, n.clone = 3L, K = 2L)
  expect_error(.hush(runSterna(tr, n.basis = nrow(tr) + 1L, lambda = 1, seed = 1L)),
               "only")
  expect_error(.hush(runSterna(tr, n.basis = 2L, lambda = -1, seed = 1L)),
               "non-negative")
})

test_that("accessors return what they promise and stamp their tables", {
  tr <- .toySim(K = 2L)
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 3L))

  b <- basisCurves(fit, times = c(0, 90, 180))
  expect_equal(dim(b), c(3L, 2L))
  expect_equal(attr(b, "times"), c(0, 90, 180))
  expect_gte(min(b), 0)
  expect_equal(colnames(b), c("b1", "b2"))

  bt <- basisCurves(fit, times = c(0, 90), export.table = TRUE)
  expect_s3_class(bt, "data.frame")
  expect_identical(unique(bt$method_version), .methodVersion("fit.sterna"))
  expect_equal(nrow(bt), 4L)

  w <- cloneWeights(fit)
  expect_equal(attr(w, "scale"), fit@scale)
  wt <- cloneWeights(fit, export.table = TRUE)
  expect_identical(unique(wt$method_version), .methodVersion("fit.sterna"))
  expect_equal(wt$clone, rownames(tr))
  expect_equal(wt$scale, unname(fit@scale))

  expect_error(basisCurves(fit, times = c(0, 1e6)), "outside the basis range")
  expect_error(cloneWeights(tr), "SternaFit")
  expect_error(basisCurves(tr), "SternaFit")
})

test_that("a fixed dispersion is honoured exactly", {
  tr <- .toySim(K = 2L)
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 3L,
                         control = sternaControl(dispersion = 12)))
  expect_equal(fit@dispersion, 12)
})

## ---------------------------------------------------------------------------
## Annotated subsets: the paper-faithful separate fit per level.
## ---------------------------------------------------------------------------

.subsetSet <- function(seed = 1L) {
  tr <- .quiet(simulateTrajectories(n.group = 6L, n.clone = 20L, K = 2L,
                                    times = c(0, 30, 90, 180), seed = seed,
                                    ragged = FALSE))
  ## A per-clone annotation, which is what a DRTC-style label is. It is
  ## not a timepoint and it is not a sample attribute.
  SummarizedExperiment::rowData(tr)$drtc <-
    rep(c("in", "out"), length.out = nrow(tr))
  tr
}

test_that("subset.by fits each level on its own", {
  tr <- .subsetSet()
  fits <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                          subset.by = "drtc"))
  expect_s3_class(fits, "SternaFitList")
  expect_identical(names(fits), c("in", "out"))
  expect_identical(attr(fits, "subset.by"), "drtc")
  for (f in fits) expect_s4_class(f, "SternaFit")
  ## Every clone lands in exactly one fit, and nothing is lost.
  expect_identical(sum(vapply(fits, function(f) nrow(f@beta), integer(1L))),
                   nrow(tr))
  expect_identical(
    sort(unlist(lapply(fits, function(f) rownames(f@beta)), use.names = FALSE)),
    sort(rownames(tr)))

  ## Each level's fit is the fit of that level alone. This is the claim
  ## that makes the path paper-faithful rather than a convenience.
  g <- as.character(SummarizedExperiment::rowData(tr)$drtc)
  alone <- .hush(runSterna(tr[g == "in", ], n.basis = 2L, lambda = 1,
                           seed = 1L))
  expect_equal(fits[["in"]]@beta, alone@beta)
  expect_equal(fits[["in"]]@basisPar, alone@basisPar)
  expect_equal(fits[["in"]]@dispersion, alone@dispersion)
})

test_that("a separate fit per level is a separate basis per level", {
  ## The thing the documentation warns about, asserted so that nobody
  ## later reads component names across levels and finds it worked by
  ## accident on their data.
  tr <- .subsetSet()
  fits <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                          subset.by = "drtc"))
  expect_false(isTRUE(all.equal(fits[["in"]]@basisPar,
                                fits[["out"]]@basisPar)))
  ## And it says so when it runs, rather than only in the manual. The
  ## weight-collapse warning also fires on a cohort this small, which is
  ## correct and is not what is being read here.
  expect_message(suppressWarnings(
    runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L, subset.by = "drtc")),
    "own basis")
})

test_that("a column name and an equivalent vector agree", {
  tr <- .subsetSet()
  g <- as.character(SummarizedExperiment::rowData(tr)$drtc)
  a <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                       subset.by = "drtc"))
  b <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                       subset.by = g))
  expect_identical(names(a), names(b))
  expect_equal(a[["in"]]@beta, b[["in"]]@beta)
})

test_that("a subset that cannot be fitted is refused, not fitted badly", {
  tr <- .subsetSet()
  n <- nrow(tr)
  e <- function(v, m) expect_error(
    runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L, subset.by = v), m)
  ## One level is one fit, so the argument would be doing nothing.
  e(rep("a", n), "only the level")
  ## A level of one clone gives a basis estimated from that clone.
  e(c("a", rep("b", n - 1L)), "fewer than two")
  ## A clone with no annotation belongs to no level, which is a decision
  ## for the caller rather than a level called NA.
  e(c(NA, rep(c("a", "b"), length.out = n - 1L)), "missing value")
  e(rep(c("a", "b"), length.out = n - 1L), "but there are")
  expect_error(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         subset.by = "status"), "is not in")
})

test_that("the list prints what it is and what it is not", {
  tr <- .subsetSet()
  fits <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                          subset.by = "drtc"))
  ## Not .hush: the thing being read is what it writes to the message
  ## stream, so suppressing that leaves nothing to assert about.
  out <- utils::capture.output(print(fits), type = "message")
  txt <- paste(out, collapse = " ")
  expect_match(txt, "SternaFitList")
  expect_match(txt, "not comparable by name")
  expect_match(txt, "drtc")
})
