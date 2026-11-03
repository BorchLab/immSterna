## The elbow finder, against kneed itself.
##
## The published assignment step uses it to decide, per component, which
## clones belong to that component, so every "n clones in basis k" the
## paper reports depends on it. It is also the one piece of the published
## analysis the Methods do not describe at all.

test_that("relative extrema match scipy's argrelextrema", {
  ## order = 1, mode = "clip": an endpoint is compared against itself on
  ## the missing side, so it only has to beat its one real neighbor.
  expect_identical(.relExtrema(c(1, 3, 2), TRUE), 2L)
  expect_identical(.relExtrema(c(3, 1, 2), TRUE), c(1L, 3L))
  expect_identical(.relExtrema(c(1, 3, 2), FALSE), c(1L, 3L))
  ## Non-strict, so every point of a plateau counts. np.greater_equal does
  ## this and the knee search relies on it.
  expect_identical(.relExtrema(c(1, 2, 2, 2, 1), TRUE), 2:4)
  expect_identical(.relExtrema(rep(5, 4), TRUE), 1:4)
  expect_identical(.relExtrema(rep(5, 4), FALSE), 1:4)
  ## Monotone: the ends only.
  expect_identical(.relExtrema(1:5, TRUE), 5L)
  expect_identical(.relExtrema(1:5, FALSE), 1L)
})

test_that("the elbow matches kneed on every curve with real shape", {
  fx <- readRDS(testthat::test_path("testdata", "knee-fixture.rds"))
  expect_identical(fx$meta$kneed, "0.8.5")
  expect_identical(fx$meta$curve, "convex")
  expect_identical(fx$meta$direction, "decreasing")
  expect_identical(as.numeric(fx$meta$S), 10)
  expect_identical(as.integer(fx$meta$polynomial_degree), 4L)

  refused <- character(0L)
  for (cs in fx$cases) {
    got <- .kneeLocator(cs$y, S = 10, polynomial.degree = 4L)
    if (is.na(got)) {
      refused <- c(refused, cs$label)
      expect_true(nzchar(attr(got, "reason")), info = cs$label)
      next
    }
    expect_identical(as.integer(got), cs$knee, info = cs$label)
    expect_equal(cs$y[[got]], cs$cutoff, info = cs$label)
    ## The published rule keeps clones strictly above the cutoff.
    expect_identical(sum(cs$y > cs$y[[got]]), cs$n.kept, info = cs$label)
  }

  ## Eleven of thirteen agree exactly, and the two that do not are the two
  ## where kneed's answer comes out of floating-point noise. Naming them
  ## keeps this from drifting into "mostly agrees".
  expect_setequal(refused, c("linear_n100", "constant_n100"))
  expect_length(fx$cases, 13L)
})

test_that("a curve with no elbow is refused rather than guessed", {
  ## A straight line fits a degree-4 polynomial exactly, so the difference
  ## curve is noise at 1e-16 and half its points qualify as maxima.
  flat <- .kneeLocator(seq(1, 0, length.out = 100L))
  expect_true(is.na(flat))
  expect_match(attr(flat, "reason"), "numerical noise")

  ## A constant curve makes the normalization divide by a range of 1e-15.
  const <- .kneeLocator(rep(0.25, 100L))
  expect_true(is.na(const))
  expect_match(attr(const, "reason"), "constant")
})

test_that("the elbow finder validates its input", {
  expect_error(.kneeLocator(c(1, 2, NA, 4, 5, 6)), "finite")
  expect_error(.kneeLocator(as.character(1:10)), "finite and numeric")
  expect_error(.kneeLocator(c(5, 4, 3, 2, 1)), "too few")
})

test_that("a sharper elbow survives a higher sensitivity threshold", {
  ## S is the sensitivity: larger means a knee has to be more pronounced.
  ## A clean step keeps its elbow at S = 10, which is the published value.
  step <- c(rep(0.9, 20L), rep(0.01, 100L))
  expect_false(is.na(.kneeLocator(step, S = 1)))
  expect_false(is.na(.kneeLocator(step, S = 10)))
})
