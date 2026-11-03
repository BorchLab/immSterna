## Why a fit above K = 1 reports a gradient of 1e8 and status 1.
##
## The inner Hessian is block diagonal with one K by K block per clone,
## which is the structural fact the whole backend choice rests on. TMB's
## Laplace term is 0.5 * log det H, and because H is block diagonal that is
## 0.5 * sum_i log det H_i. So the approximation exists only if EVERY
## clone's block is positive definite, and one clone is enough to destroy
## the marginal objective for the whole cohort.
##
## That is what happens. A low-abundance clone with a flat profile has
## weights its own handful of observations cannot identify, its block goes
## near-singular, and an infinitesimal change in a shared parameter pushes
## the smallest eigenvalue through zero. The Cholesky then fails and the
## objective returns NaN. The reported gradient is a finite difference
## across that cliff, which is why it reads 1e8 rather than 1e-4.
##
## These tests pin the mechanizm. Two of them assert the defect is still
## present, deliberately, so that fixing the engine breaks them and the
## guard has to be updated on purpose rather than drifting.

## Smallest eigenvalue of each clone's block, closed form at K = 2.
.minEigPerClone <- function(obj, par.full) {
  rn <- names(obj$env$par)[obj$env$random]
  i.s <- which(rn == "log.s")
  i.e <- which(rn == "eta")
  H <- obj$env$spHess(par.full, random = TRUE)
  a <- as.vector(as.matrix(H[cbind(i.s, i.s)]))
  d <- as.vector(as.matrix(H[cbind(i.e, i.e)]))
  b <- as.vector(as.matrix(H[cbind(i.s, i.e)]))
  (a + d) / 2 - sqrt(((a - d) / 2)^2 + b^2)
}

.singularFixture <- function() {
  set.seed(12)
  tr <- .nullFlatSet(6L, 60L, times = c(0, 30, 90, 180))
  ctl <- sternaControl()
  built <- .sternaADFun(tr, 2L, 0.1, 1L, ctl, random = TRUE)
  opt <- .quiet(.sternaOptimize(built, ctl))
  list(tr = tr, built = built, obj = built$obj, opt = opt, ctl = ctl)
}

test_that("one clone's block is near-singular while the rest are not", {
  f <- .singularFixture()
  lmin <- .minEigPerClone(f$obj, f$obj$env$last.par.best)

  expect_length(lmin, nrow(f$tr))
  ## The population is healthy. The pathology is one clone, not a trend.
  expect_gt(stats::median(lmin), 0.1)
  expect_lt(min(lmin), 1e-4)
  expect_equal(sum(lmin < 1e-4), 1L)
  ## Four orders of magnitude between the worst clone and the median is
  ## what makes this a cliff rather than a gradient.
  expect_gt(stats::median(lmin) / min(lmin), 1e4)

  ## It is not an under-observation artifact: the offending clone has as
  ## many positive observations as there are parameters to support, and
  ## more. If this ever fails, the cause moved and the rest of this file
  ## is describing something else.
  dat <- f$built$dat
  k <- which.min(lmin)
  npos <- sum(dat$count[dat$clone == k] > 0)
  expect_gte(npos, 2L)
})

test_that("the objective is NaN exactly when an eigenvalue goes negative", {
  f <- .singularFixture()
  j <- which(names(f$opt$par) == "log.eta.sd")

  ## Deltas chosen from a sweep: the sign that lowers the eigenvalue takes
  ## it through zero within 1e-8, and it comes back positive by 1e-6.
  deltas <- c(1e-9, -1e-9, 5e-9, -5e-9, 1e-8, -1e-8, 1e-7, -1e-7,
              1e-6, -1e-6)
  got <- vapply(deltas, function(d) {
    p <- f$opt$par
    p[j] <- p[j] + d
    v <- suppressWarnings(as.numeric(f$obj$fn(p)))
    e <- min(.minEigPerClone(f$obj, f$obj$env$last.par))
    c(finite = as.numeric(is.finite(v)), pd = as.numeric(e > 0))
  }, numeric(2L))

  ## The whole claim, in one assertion: finiteness of the marginal
  ## objective and positive definiteness of the inner Hessian are the same
  ## event, at every probe point.
  expect_identical(got["finite", ], got["pd", ])
  ## And the sweep has to contain both outcomes, or the assertion above is
  ## vacuous.
  expect_true(any(got["finite", ] == 0))
  expect_true(any(got["finite", ] == 1))
})

test_that("a cohort with no near-singular block converges cleanly", {
  ## The positive control, and the reason this is a per-clone accident
  ## rather than a property of K. Same generator, same K, more clones, no
  ## pathological block, and the gradient lands where grad.tol expects it.
  set.seed(12)
  tr <- .nullFlatSet(8L, 120L, times = c(0, 30, 90, 180))
  ctl <- sternaControl()
  built <- .sternaADFun(tr, 2L, 0.1, 1L, ctl, random = TRUE)
  opt <- .quiet(.sternaOptimize(built, ctl))

  expect_equal(sum(.minEigPerClone(built$obj, built$obj$env$last.par.best) < 1e-4),
               0L)
  expect_identical(opt$convergence, 0L)
  expect_lt(opt$gradient.norm, ctl$grad.tol)
})

test_that("K = 1 cannot hit this, because a scalar block cannot be flat", {
  ## At K = 1 `eta` is mapped off and the only random effect is the scalar
  ## log.s per clone. A 1 by 1 block is the second derivative of a
  ## log-concave negative binomial term plus a positive prior precision, so
  ## it is strictly positive. This is the whole reason K = 1 converges and
  ## nothing above it reliably does.
  f <- .singularFixture()
  ctl <- sternaControl()
  b1 <- .sternaADFun(f$tr, 1L, 0.1, 1L, ctl, random = TRUE)
  o1 <- .quiet(.sternaOptimize(b1, ctl))

  expect_identical(names(b1$random), NULL)
  expect_identical(b1$random, "log.s")
  expect_identical(o1$convergence, 0L)
  expect_lt(o1$gradient.norm, ctl$grad.tol)
})

test_that("the step test distinguishes a failed inner solve from a mode flip", {
  ## This guard previously asserted the defect, and was updated on purpose
  ## when the engine learned to tell the two apart.
  ##
  ## The trap is still present in `jump` and `ratio` and so is still
  ## asserted here: a non-finite probe collapses to `jump = Inf` and
  ## `ratio = 1`, which satisfies `jump > 0.01 && ratio < 3`, the condition
  ## for the benign mode-flip message. Anything reading only those two
  ## fields will still misclassify an indefinite inner Hessian.
  ##
  ## What changed is that `finite` now records which case it was, and
  ## `.fitSterna()` consults it together with `.cloneConditioning()` before
  ## choosing a message. See `test-conditioning.R` for the fit-level
  ## behavior.
  f <- .singularFixture()
  step <- .sternaStepTest(f$obj, f$opt$par)

  expect_identical(step$jump, Inf)
  expect_identical(step$ratio, 1)
  ## The trap that `jump` and `ratio` alone would still fall into.
  expect_true(isTRUE(step$jump > 0.01) && isTRUE(step$ratio < 3))
  ## And the field that avoids it.
  expect_false(step$finite)
})
