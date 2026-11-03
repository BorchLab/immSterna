## Per-clone intervals, checked at each of the three places they can be
## wrong: the matrix inverse, the propagation from the sampling scale to
## the reported one, and the claim that an interval covers.
##
## The last is the only one that is the statistic. The first two are
## arithmetic, and are oracled against references that know nothing about
## this package.

test_that("the stack inverse is the inverse", {
  ## One solve() per slice, which is the thing the stacked version exists
  ## to avoid doing.
  set.seed(1)
  for (K in 1:4) {
    nC <- 7L
    A <- array(0, c(nC, K, K))
    for (i in seq_len(nC)) {
      R <- matrix(stats::rnorm(K * K), K, K)
      A[i, , ] <- crossprod(R) + diag(K) * 0.5
    }
    got <- .invStack(A)
    for (i in seq_len(nC)) {
      expect_equal(matrix(got[i, , ], K, K),
                   solve(matrix(A[i, , ], K, K)),
                   tolerance = 1e-10,
                   info = sprintf("K=%d clone=%d", K, i))
    }
    ## Symmetric, because a covariance is.
    for (i in seq_len(nC)) {
      m <- matrix(got[i, , ], K, K)
      expect_equal(m, t(m), tolerance = 1e-14)
    }
  }
})

test_that("the stack inverse refuses what it cannot invert", {
  ## The expected information is positive definite for every clone
  ## algebraically, so a block that will not factor is a defect in the
  ## assembly. Absorbing it would turn a defect into a quiet number.
  A <- array(0, c(2L, 2L, 2L))
  A[1L, , ] <- diag(2L)
  A[2L, , ] <- matrix(c(1, 2, 2, 1), 2L, 2L)
  expect_error(.invStack(A), "will not factor")
  expect_error(.invStack(A), "positive definite by construction")
})

test_that("the softmax Jacobian is the softmax Jacobian", {
  ## numDeriv on the map itself, which is written in one line and shares
  ## nothing with the closed form.
  skip_if_not_installed("numDeriv")
  set.seed(3)
  for (K in 2:5) {
    eta <- stats::rnorm(K - 1L, 0, 0.8)
    p <- as.vector(.softmaxWeights(matrix(eta, 1L), K))
    J <- matrix(0, K, K - 1L)
    for (k in seq_len(K)) {
      for (j in seq_len(K - 1L)) J[k, j] <- p[k] * ((k == j) - p[j])
    }
    nd <- numDeriv::jacobian(
      function(e) as.vector(.softmaxWeights(matrix(e, 1L), K)), eta)
    expect_equal(nd, J, tolerance = 1e-8, info = sprintf("K=%d", K))
  }
})

test_that("the delta-method variance is exact in the small-variance limit", {
  ## A first-order variance is not the variance of a nonlinear function.
  ## It becomes one as the variance shrinks, so that limit is the oracle:
  ## shrinking Sigma by t^2 must drive the ratio against Monte Carlo to
  ## one. A wrong Jacobian converges to something else, and a Jacobian
  ## that is merely mis-scaled converges to a constant that is not one.
  ##
  ## Measured at 400,000 draws: within 0.008 at t = 0.1 and 0.001 at
  ## t = 0.01 for K up to 4, the latter being the Monte Carlo floor.
  ## 60,000 draws here, so the floor is about 0.003.
  skip_on_cran()
  set.seed(5)
  n.draw <- 60000L
  for (K in c(2L, 3L, 4L)) {
    eta <- stats::rnorm(K - 1L, 0, 0.8)
    p <- .softmaxWeights(matrix(eta, 1L), K)
    R <- matrix(stats::rnorm((K - 1L)^2), K - 1L, K - 1L)
    S0 <- crossprod(R) / (K - 1L) + diag(K - 1L, x = 0.3)
    ratio <- vapply(c(0.3, 0.1, 0.02), function(t) {
      S <- S0 * t^2
      sig <- array(S, c(1L, K - 1L, K - 1L))
      sig[1L, , ] <- S
      an <- sqrt(as.vector(.deltaSoftmaxVar(p, sig)))
      z <- matrix(stats::rnorm(n.draw * (K - 1L)), n.draw, K - 1L) %*% chol(S)
      e <- matrix(eta, n.draw, K - 1L, byrow = TRUE) + z
      mc <- apply(.softmaxWeights(e, K), 2L, stats::sd)
      max(abs(an / mc - 1))
    }, numeric(1L))
    ## Monotone improvement, and small at the tightest.
    expect_lt(ratio[3L], ratio[1L], label = sprintf("K=%d t=0.02 vs 0.3", K))
    expect_lt(ratio[3L], 0.02, label = sprintf("K=%d at t=0.02", K))
  }
})

test_that("the quadratic form is the quadratic form", {
  set.seed(7)
  K <- 3L
  nC <- 5L
  g <- matrix(stats::rnorm(nC * K), nC, K)
  sig <- array(0, c(nC, K, K))
  for (i in seq_len(nC)) {
    R <- matrix(stats::rnorm(K * K), K, K)
    sig[i, , ] <- crossprod(R)
  }
  want <- vapply(seq_len(nC), function(i) {
    drop(g[i, ] %*% matrix(sig[i, , ], K, K) %*% g[i, ])
  }, numeric(1L))
  expect_equal(.deltaQuadForm(g, sig), want, tolerance = 1e-12)
})

test_that("the canonical weights are a shifted softmax of the fitted logits", {
  ## The algebra the whole reconstruction rests on. Canonicalization
  ## divides component k by its peak c_k and reorders, and dividing by
  ## c_k adds log c_k to that component's logit, so the canonical weights
  ## are softmax(eta + log c) permuted. At two components that makes the
  ## canonical logit an affine function of the fitted eta with slope
  ## exactly plus or minus one, and nothing else.
  s <- .ciSim(4L, 120L, 2L, c(0, 14, 30, 60, 90, 180), seed = 4L)
  fit <- .ciFitAtTruth(s)
  dat <- .sternaData(s$tr, s$spec, 0)
  st <- .cloneLaplaceState(dat, s$psi, 2L)
  lg <- stats::qlogis(pmin(pmax(fit@beta[, 1L], 1e-12), 1 - 1e-12))
  m <- stats::lm(lg ~ st$v[, 1L])
  expect_equal(abs(unname(stats::coef(m)[2L])), 1, tolerance = 1e-6)
  expect_lt(stats::sd(stats::resid(m)), 1e-6)
})

test_that("the expansion point has to be a conditional mode", {
  ## The guard used to recompute the modes with `.cloneLaplaceState()`
  ## and compare them to the fit. That was wrong in both directions: it
  ## aborted converged cohorts because that function substitutes the
  ## prior mean for clones whose Newton has not settled, and it could not
  ## see a covariance evaluated at the wrong point, because the fixture
  ## defined the fit's own weights from the same substituted `v`.
  ##
  ## The point is now the fit's own estimate, recovered by inverting
  ## canonicalization, and the guard is the property that matters: a
  ## conditional mode is where the score vanishes, so the Newton step
  ## from it must be negligible. Measured on converged fits and on
  ## at-truth fixtures it runs 4.6e-12 to 1.1e-06.
  s <- .ciSim(4L, 100L, 2L, c(0, 14, 30, 60, 90, 180), seed = 6L)
  fit <- .ciFitAtTruth(s)
  expect_silent(w <- cloneWeights(fit, intervals = TRUE))

  ## Positive control: move the stored estimates and it must refuse.
  bad <- fit
  b <- bad@beta
  b[1L, ] <- rev(b[1L, ])
  bad@beta <- b
  expect_error(cloneWeights(bad, intervals = TRUE),
               "not conditional modes")
  bad2 <- fit
  bad2@scale <- bad2@scale * 2
  expect_error(cloneWeights(bad2, intervals = TRUE),
               "not conditional modes")
})

test_that("an interval cannot leave the range its quantity lives in", {
  s <- .ciSim(4L, 150L, 3L, c(0, 14, 30, 60, 90, 180), seed = 8L)
  fit <- .ciFitAtTruth(s)
  w <- cloneWeights(fit, intervals = TRUE)
  lo <- attr(w, "lower")
  up <- attr(w, "upper")
  ## A weight is a proportion, and the interval is built on the logit
  ## scale, so this holds by construction rather than by clamping.
  expect_true(all(lo > 0 & lo < 1))
  expect_true(all(up > 0 & up < 1))
  expect_true(all(lo <= w + 1e-12))
  expect_true(all(w <= up + 1e-12))
  ## An amplitude is positive, and the interval is built on the log scale.
  expect_true(all(attr(w, "scale.lower") > 0))
  expect_true(all(attr(w, "scale.lower") <= as.vector(fit@scale) + 1e-12))
  expect_true(all(as.vector(fit@scale) <= attr(w, "scale.upper") + 1e-12))
  ## A wider level is a wider interval, everywhere.
  w9 <- cloneWeights(fit, intervals = TRUE, level = 0.99)
  expect_true(all(attr(w9, "lower") <= lo + 1e-12))
  expect_true(all(attr(w9, "upper") >= up - 1e-12))
})

test_that("two components share one standard error, because they share one number", {
  ## At K = 2 the second weight is one minus the first, so its variance
  ## is identical and its interval is the reflection. If these ever come
  ## apart, the Jacobian has stopped being the softmax Jacobian.
  s <- .ciSim(4L, 120L, 2L, c(0, 14, 30, 60, 90, 180), seed = 9L)
  fit <- .ciFitAtTruth(s)
  w <- cloneWeights(fit, intervals = TRUE)
  se <- attr(w, "se")
  expect_equal(se[, 1L], se[, 2L], ignore_attr = TRUE, tolerance = 1e-12)
  expect_equal(attr(w, "lower")[, 1L], 1 - attr(w, "upper")[, 2L],
               ignore_attr = TRUE, tolerance = 1e-10)
})

test_that("one component has no shape to be uncertain about", {
  s <- .ciSim(4L, 100L, 1L, c(0, 14, 30, 60, 90, 180), seed = 10L)
  fit <- .ciFitAtTruth(s)
  w <- cloneWeights(fit, intervals = TRUE)
  ## The weight is one by definition, not by estimation, so a confidence
  ## interval on it is the point itself rather than a narrow interval.
  expect_equal(as.vector(attr(w, "se")), rep(0, nrow(w)))
  expect_equal(as.vector(attr(w, "lower")), rep(1, nrow(w)))
  expect_equal(as.vector(attr(w, "upper")), rep(1, nrow(w)))
  ## The amplitude is still estimated, so it still has one.
  expect_true(all(attr(w, "scale.se") > 0))
})

test_that("the table keeps each estimate beside its own interval", {
  s <- .ciSim(4L, 80L, 2L, c(0, 14, 30, 60, 90, 180), seed = 12L)
  fit <- .ciFitAtTruth(s)
  tab <- cloneWeights(fit, intervals = TRUE, export.table = TRUE)
  expect_identical(names(tab), c(
    "clone",
    "b1", "b1.se", "b1.lower", "b1.upper",
    "b2", "b2.se", "b2.lower", "b2.upper",
    "scale", "scale.se", "scale.lower", "scale.upper",
    "method_version"))
  expect_identical(nrow(tab), nrow(fit@beta))
  ## Without intervals the table is what it always was.
  plain <- cloneWeights(fit, export.table = TRUE)
  expect_identical(names(plain),
                   c("clone", "b1", "b2", "scale", "method_version"))
  expect_equal(tab$b1, plain$b1)
})

test_that("intervals are refused where there is nothing to report", {
  s <- .ciSim(3L, 60L, 2L, c(0, 14, 30, 60, 90, 180), seed = 13L)
  fit <- .ciFitAtTruth(s)
  expect_error(cloneWeights(fit, intervals = TRUE, level = 1), "strictly between")
  expect_error(cloneWeights(fit, intervals = TRUE, level = 0), "strictly between")
  expect_error(cloneWeights(fit, intervals = TRUE, level = c(0.9, 0.95)),
               "one number")
  expect_error(cloneWeights(fit, intervals = NA), "TRUE or FALSE")

  ## The published engine reports point estimates, so there is no
  ## uncertainty to convert. Saying so beats returning a zero.
  d <- fit
  d@engine <- "decomptcr"
  expect_error(cloneWeights(d, intervals = TRUE), "only available")

  ## And a fit with no data cannot have anything recomputed from it.
  nd <- fit
  nd@data <- NULL
  expect_error(cloneWeights(nd, intervals = TRUE), "carries no data")
})

test_that("the intervals cover at close to their nominal level", {
  ## The statistic's own claim, simulated under the condition it is
  ## stated under: the shared parameters are known and the clone
  ## estimates sit at their conditional modes.
  ##
  ## Measured at 600 clones over six sampling days and five data seeds:
  ## 0.939 at two components and 0.939 at three, against a nominal 0.95.
  ## The shortfall is the Gaussian approximation to a skewed conditional
  ## and it is carried by the clones whose intervals are widest, where a
  ## weight is least identified. That is the opposite direction to the
  ## *marginal* Laplace error in this model, and was measured rather than
  ## read across from it.
  ##
  ## Reduced to 250 clones here. The binomial standard error at 250 by K
  ## indicators is about 0.010 at K = 2, so the band is wide enough to be
  ## a band and narrow enough to notice a real loss of coverage.
  ## tests/validation/test-intervals-full.R runs the measured sizes.
  skip_on_cran()
  times <- c(0, 14, 30, 60, 90, 180)
  for (K in c(2L, 3L)) {
    got <- .ciCoverage(4L, 250L, K, times, seed = 100L + K)
    cat(sprintf("\n  K=%d: coverage %.4f on %d clones, per component %s, width %.3f\n",
                K, got$coverage, got$n.clone,
                paste(sprintf("%.3f", got$per.component), collapse = " "),
                got$width))
    expect_gt(got$coverage, 0.88)
    expect_lt(got$coverage, 0.99)
  }

  ## A positive control. An interval that covered whatever happened would
  ## pass the band above, so a deliberately too-narrow level has to fail
  ## to cover. At 0.5 the nominal coverage is half.
  got <- .ciCoverage(4L, 250L, 2L, times, seed = 103L, level = 0.5)
  cat(sprintf("  level 0.5: coverage %.4f\n", got$coverage))
  expect_lt(got$coverage, 0.62)
  expect_gt(got$coverage, 0.38)
})

## ---------------------------------------------------------------------------
## The oracle that was missing, and the fixture that was hiding the need
## for it.
##
## Everything above runs on components built as one Gaussian bump
## translated in time, so every peak height is the same to within 5
## percent and the hump times increase with k. Both are special cases, and
## between them they made two whole code paths invisible:
##
##   - At equal peak heights the canonical weights equal the fitted ones,
##     because canonicalization divides component k by its own peak and so
##     adds log(c_k) to its logit. Every quantity that must be evaluated
##     at the canonical weights was indistinguishable from the same
##     quantity at the fitted ones. The shipped weight interval used the
##     wrong one.
##   - With increasing hump times, `order(peak)` is the identity, so none
##     of the fitted-to-canonical permutations did anything. Reversing the
##     standard error columns outright at K = 3 passed.
##
## So these run at unequal heights and a shuffled order, against an
## oracle that differentiates the whole chain numerically.
## ---------------------------------------------------------------------------

test_that("the fixture can tell the two parameterizations apart", {
  ## Asserted, not assumed. A fixture that cannot distinguish them makes
  ## every test below vacuous, which is how the defect survived.
  skip_if_not_installed("numDeriv")
  s <- .ciSim(4L, 120L, 3L, c(0, 14, 30, 60, 90, 180), seed = 21L,
              height = c(1.2, 3.3, 2.0), shuffle = TRUE)
  fit <- .ciFitAtTruth(s)
  ex <- .ciExactSe(fit, 1L)
  expect_gt(ex$spread, 2)
  expect_false(identical(ex$order, seq_len(fit@K)))
  ## A 3-cycle, so no pair swap can imitate it either.
  expect_false(identical(sort(ex$order[1:2]), 1:2))
})

test_that("the weight standard error matches an exact Jacobian", {
  skip_if_not_installed("numDeriv")
  for (cfg in list(list(K = 3L, height = c(1.2, 3.3, 2.0), shuffle = TRUE),
                   list(K = 4L, height = c(1.0, 2.6, 1.6, 3.4), shuffle = TRUE),
                   list(K = 2L, height = c(1.3, 3.1), shuffle = FALSE))) {
    s <- .ciSim(4L, 120L, cfg$K, c(0, 14, 30, 60, 90, 180), seed = 22L,
                height = cfg$height, shuffle = cfg$shuffle)
    fit <- .ciFitAtTruth(s)
    w <- cloneWeights(fit, intervals = TRUE)
    idx <- seq_len(min(40L, nrow(w)))
    ex <- .ciExactSe(fit, idx)
    r <- attr(w, "se")[idx, , drop = FALSE] / ex$weight
    lab <- sprintf("K=%d spread=%.1fx ord=%s", cfg$K, ex$spread,
                   paste(ex$order, collapse = ","))
    ## Exact, not approximate: both sides are the same first-order
    ## quantity, one in closed form and one by numeric differentiation.
    expect_equal(max(abs(r - 1)), 0, tolerance = 1e-5, info = lab)
  }
})

test_that("the amplitude standard error matches an exact gradient", {
  ## This had no oracle at all. Five separate mutations of the gradient
  ## assembly left the whole suite green: dropping the trailing 1, which
  ## is log s's own unit derivative; dropping the `- p` term; zeroing the
  ## weight block entirely; and two sign flips. The only assertions on it
  ## were that it is positive and that the interval brackets the estimate,
  ## which hold for any non-negative number including zero.
  skip_if_not_installed("numDeriv")
  s <- .ciSim(4L, 120L, 3L, c(0, 14, 30, 60, 90, 180), seed = 23L,
              height = c(1.2, 3.3, 2.0), shuffle = TRUE)
  fit <- .ciFitAtTruth(s)
  w <- cloneWeights(fit, intervals = TRUE)
  idx <- seq_len(min(40L, nrow(w)))
  ex <- .ciExactSe(fit, idx)
  ## The reported se is on the natural scale, se(s) = s * se(log s).
  got <- attr(w, "scale.se")[idx] / as.vector(fit@scale)[idx]
  expect_equal(max(abs(got / ex$amplitude - 1)), 0, tolerance = 1e-5)
  ## And it is not nearly zero, so the comparison has something in it.
  expect_gt(min(ex$amplitude), 1e-3)
})

test_that("intervals still cover when the components differ in height", {
  ## The coverage simulation compared the truth in the FITTED
  ## parameterization against an interval around the CANONICAL estimate.
  ## At equal peak heights those are the same numbers. At 3.55-fold they
  ## are not, and coverage against the old truth reads 0.54.
  skip_on_cran()
  got <- .ciCoverage(4L, 250L, 3L, c(0, 14, 30, 60, 90, 180), seed = 24L,
                     height = c(1.2, 3.3, 2.0), shuffle = TRUE)
  cat(sprintf("\n  unequal peaks, shuffled order: coverage %.4f on %d clones, per component %s\n",
              got$coverage, got$n.clone,
              paste(sprintf("%.3f", got$per.component), collapse = " ")))
  expect_gt(got$coverage, 0.88)
  expect_lt(got$coverage, 0.99)
})

test_that("a table with intervals says which interval it is", {
  ## The interval is a statistic of its own: its own expansion point, its
  ## own approximation, its own measured coverage. Sharing the fit's
  ## stamp would mean that changing the interval re-stamps the point
  ## estimates and declares numbers incomparable that never moved.
  s <- .ciSim(4L, 60L, 2L, c(0, 14, 30, 60, 90, 180), seed = 25L)
  fit <- .ciFitAtTruth(s)
  plain <- cloneWeights(fit, export.table = TRUE)
  withci <- cloneWeights(fit, intervals = TRUE, export.table = TRUE)
  expect_identical(unique(plain$method_version), "sterna.fit/1")
  expect_identical(unique(withci$method_version), "interval.laplace/1")
  ## And the point estimates in the two tables are the same numbers, so
  ## the different stamp is about the interval and not about them.
  expect_equal(withci$b1, plain$b1)
  expect_equal(withci$scale, plain$scale)
})
