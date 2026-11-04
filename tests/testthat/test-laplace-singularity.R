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
## These tests pin the mechanism. Two of them assert the defect is still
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

.stepStub <- function(mode) {
  ## `.sternaStepTest()` reads only `gr` and `fn`. The gradient picks the
  ## coordinate to probe and its sign picks the direction, and the
  ## objective supplies the two probe values. Nothing else is touched, so
  ## both cases can be written down exactly instead of fitted for.
  par0 <- c(log.theta = 1, eta.sd = 2)
  obj <- list(
    gr = function(p) c(0.5, -3),
    fn = function(p) {
      off <- max(abs(unname(p) - unname(par0)))
      if (off == 0) return(100)
      ## A failed inner solve returns nothing usable at either probe.
      if (identical(mode, "failed")) return(NaN)
      ## A mode flip shifts the objective by about a constant, so the far
      ## probe is roughly twice the near one and the ratio looks benign.
      100 + if (off > 5e-7) 1.0 else 0.5
    }
  )
  list(obj = obj, par = par0)
}

test_that("the step test distinguishes a failed inner solve from a mode flip", {
  ## Written against a stub rather than a fit, because the claim is about
  ## how `.sternaStepTest()` branches and not about any cohort. Whether a
  ## real fit lands on the positive-definite boundary is a property of the
  ## platform's linear algebra, which the block below handles.
  ##
  ## The point is that the two cases are indistinguishable from `jump` and
  ## `ratio`. Both satisfy `jump > 0.01 && ratio < 3`, the condition for
  ## the benign mode-flip message, so anything reading only those two
  ## fields misclassifies an indefinite inner Hessian. `finite` is the
  ## field that separates them, and `.fitSterna()` consults it together
  ## with `.cloneConditioning()` before choosing a message. See
  ## test-conditioning.R for the fit-level behavior.
  bad <- .stepStub("failed")
  flip <- .stepStub("flip")
  sb <- .sternaStepTest(bad$obj, bad$par)
  sf <- .sternaStepTest(flip$obj, flip$par)

  ## The same coordinate is probed in both, or they are not comparable.
  expect_identical(sb$index, sf$index)
  expect_identical(sb$parameter, "eta.sd")

  ## The trap, stated as the thing it is: one condition, both cases.
  trap <- function(x) isTRUE(x$jump > 0.01) && isTRUE(x$ratio < 3)
  expect_true(trap(sb))
  expect_true(trap(sf))

  ## And the field that avoids it, which is the only one that differs.
  expect_false(sb$finite)
  expect_true(sf$finite)

  ## The values each case collapses to.
  expect_identical(sb$jump, Inf)
  expect_identical(sb$ratio, 1)
  expect_equal(sf$jump, 0.5)
  expect_equal(sf$ratio, 2)
})

test_that("a real fit can reach the failed-inner-solve case", {
  ## That the branch above is reachable from data and not only from a
  ## stub. Whether this cohort lands on the boundary depends on the
  ## linear algebra underneath: it is singular on aarch64-apple-darwin20
  ## under R 4.5.0 and is not on darwin23 under R 4.6.2, where the same
  ## fit returns jump 2.2, ratio 1.084 and finite TRUE. So it is skipped
  ## where it does not arise rather than asserted everywhere.
  f <- .singularFixture()
  step <- .sternaStepTest(f$obj, f$opt$par)

  ## Whatever this platform does, both fields are plain numbers. The
  ## Laplace objective returns its value carrying the `logarithm`
  ## attribute from the determinant inside it and `abs()` keeps
  ## attributes, while the non-finite branch assigns a bare `Inf` and
  ## strips them. So `jump` was attributed exactly when the probe was
  ## finite and bare when it was not, which made any `identical()`
  ## comparison depend on which case had occurred.
  expect_null(attributes(step$jump))
  expect_null(attributes(step$ratio))

  skip_if(step$finite, sprintf(
    "the inner solve converged on this platform: jump %.4g, ratio %.4g",
    step$jump, step$ratio))
  expect_identical(step$jump, Inf)
  expect_identical(step$ratio, 1)
  expect_false(step$finite)
})
