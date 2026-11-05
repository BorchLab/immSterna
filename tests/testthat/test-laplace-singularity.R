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

## ---------------------------------------------------------------------
## The undefined GRADIENT, which is a different failure from the
## undefined objective above and is handled separately.
##
## `nlminb` copes with an objective it cannot evaluate, by shrinking the
## step. It does not cope with a gradient it cannot evaluate: R refuses
## to pass a non-finite one to the PORT routine behind it and raises
## instead, so one such evaluation used to end the whole fit, and which
## evaluations land there depends on the platform's arithmetic. Measured
## on the censored fixture in `test-likelihood-betabinom.R`: one clone of
## 174 with a smallest eigenvalue of 4.6e-06 against a cohort median of
## 9.9e-02, 8 of 184 probe points beside the fit with a non-finite
## objective, and a restart nudged by 1e-08 dying with "NA/NaN gradient
## evaluation" on 2 of 40 draws while a fit built fresh at the same
## nudged point survived on 40 of 40.

## A stub with a cliff in parameter space, which is the shape of the real
## thing: past `cliff` neither the objective nor the gradient can be
## evaluated, and the minimum lies beyond it so the optimizer has to walk
## toward it. `die.at` additionally fails the given gradient evaluations
## wherever they fall, which is what a platform does. `throw.at` throws
## from the objective instead, which is what a defect does.
.cliffStub <- function(start = 0, cliff = 2, target = 5,
                       die.at = integer(), throw.at = integer(),
                       beyond = NULL) {
  st <- new.env(parent = emptyenv())
  st$n.fn <- 0L
  st$n.gr <- 0L
  st$gr.past <- 0L
  st$fn.at <- numeric(0L)
  st$ok.at <- numeric(0L)
  st$fatal.after <- NA_integer_
  st$ok.before <- numeric(0L)
  obj <- list(
    par = c(x = start),
    fn = function(p) {
      st$n.fn <- st$n.fn + 1L
      st$fn.at <- c(st$fn.at, unname(p))
      if (st$n.fn %in% throw.at) stop("objective defect in the stub")
      ## Carrying an attribute, because the real Laplace objective
      ## returns its value with `logarithm` attached from the determinant
      ## inside it. A stub returning a bare number cannot tell a
      ## pass-through from an `as.numeric()`.
      v <- if (unname(p) >= cliff) {
        ## `beyond` makes the far side finite and far lower, which is the
        ## objective being unbounded below at the boundary rather than
        ## merely undefined there.
        if (is.null(beyond)) NaN else beyond
      } else {
        (unname(p) - target)^2
      }
      structure(v, logarithm = TRUE)
    },
    gr = function(p) {
      st$n.gr <- st$n.gr + 1L
      if (unname(p) >= cliff) st$gr.past <- st$gr.past + 1L
      if (unname(p) >= cliff || st$n.gr %in% die.at) {
        ## Every component, which is what `TMB` does: its `gr` wraps the
        ## inner solve in `try()` and turns a failure into
        ## `rep(NaN, length(x))`. A partly bad gradient would not
        ## reproduce the `which.max()` failure this file guards.
        if (is.na(st$fatal.after)) {
          st$fatal.after <- st$n.fn
          ## Snapshot, because `ok.at` keeps growing in the attempts that
          ## run after this one and its last entry would then be theirs.
          st$ok.before <- st$ok.at
        }
        return(matrix(NaN, 1L, length(p)))
      }
      st$ok.at <- c(st$ok.at, unname(p))
      matrix(2 * (unname(p) - target), 1L, 1L)
    }
  )
  list(obj = obj, lower = -10, upper = 10, state = st)
}

test_that("nlminb asks for a gradient at its start, then only where finite", {
  ## The fact the design rests on, so it is asserted rather than assumed.
  ## Past the starting point an undefined gradient always arrives where
  ## the optimizer has accepted the objective, which is what makes a
  ## point with an evaluable gradient an accepted iterate and not merely
  ## one that was tried. The starting point is the exception, asserted at
  ## the end of this block.
  s <- .cliffStub()
  got <- suppressWarnings(
    stats::nlminb(s$obj$par, s$obj$fn, s$obj$gr,
                  lower = s$lower, upper = s$upper))
  expect_true(is.finite(got$objective))
  ## It walked into the region and stopped at its edge, so the fixture
  ## did put the cliff in the optimizer's way.
  expect_gt(s$state$n.fn, s$state$n.gr)
  expect_equal(unname(got$par), 2)
  ## And in all of that it never once asked for a gradient out there.
  expect_identical(s$state$gr.past, 0L)

  ## The exception: at its starting point it asks for both, so a start
  ## beyond the cliff raises on the first gradient rather than backing
  ## away from it. That is how an attempt raises having accepted nothing,
  ## which is the case `.sternaOptimize()` has to refuse.
  for (start in c(2, 3, 9)) {
    s2 <- .cliffStub(start = start)
    bad <- try(suppressWarnings(
      stats::nlminb(s2$obj$par, s2$obj$fn, s2$obj$gr,
                    lower = s2$lower, upper = s2$upper)), silent = TRUE)
    expect_s3_class(attr(bad, "condition"), "error")
    expect_identical(s2$state$gr.past, 1L, info = format(start))
  }
})

test_that(".lastAcceptedIterate records accepted points and passes through", {
  s <- .cliffStub()
  tr <- .lastAcceptedIterate(s$obj)
  expect_null(tr$state$par)

  ## Bit for bit what the gradient returned, shape included. `TMB` hands
  ## back a matrix and `nlminb` is given it unchanged.
  g <- tr$gr(c(x = 0))
  expect_identical(g, s$obj$gr(c(x = 0)))
  expect_identical(tr$state$par, c(x = 0))
  expect_identical(tr$state$n, 1L)

  ## A later accepted point replaces it.
  tr$gr(c(x = 1))
  expect_identical(tr$state$par, c(x = 1))
  expect_identical(tr$state$n, 2L)

  ## A point whose gradient cannot be evaluated is not accepted, and does
  ## not displace what was.
  expect_true(all(is.na(tr$gr(c(x = 4)))))
  expect_identical(tr$state$par, c(x = 1))
  expect_identical(tr$state$n, 2L)
})

test_that("a stop contributes nothing that can be ranked", {
  ## The property that matters, and the one a recorded minimum gets
  ## wrong. The objective carries `+0.5 * log det H` and is unbounded
  ## below at the boundary, so the attempt walking into it is exactly the
  ## one whose lowest touched value is lowest. Only an attempt `nlminb`
  ## returned from may be ranked, and the way to assert that from outside
  ## is by counting: a stop has to leave an NA in the trace rather than a
  ## number, so anything that gave it an objective would show up here.
  ctl <- sternaControl()
  expect_gte(ctl$n.restart, 1L)

  s <- .cliffStub(die.at = 3L)
  opt <- .quiet(.sternaOptimize(s, ctl))
  expect_gte(opt$attempts.raised, 1L)
  ## On this stub `nlminb` returns a finite objective whenever it returns
  ## at all, so every non-finite entry in the trace is a stop and the two
  ## counts have to agree with each other and with the trace.
  expect_identical(sum(is.na(opt$trace)), opt$attempts.raised)
  expect_identical(opt$attempts.failed, opt$attempts.raised)
  ## And the reported objective is the best of the entries that came back
  ## from `nlminb`, not something a stop supplied.
  live <- opt$trace[is.finite(opt$trace)]
  expect_gt(length(live), 0L)
  expect_identical(opt$objective, min(live))

  ## The end-to-end form, on an objective that really is far lower past
  ## the boundary. Nothing out there is ever an accepted iterate, because
  ## its gradient cannot be evaluated, and nothing a stop touched is ever
  ## ranked, so the fit does not report it.
  s2 <- .cliffStub(target = 0, cliff = 1, beyond = -1000)
  opt2 <- .quiet(.sternaOptimize(s2, ctl))
  expect_true(is.finite(opt2$objective))
  expect_gt(opt2$objective, -1000)
  ## The positive control for that: the far side is reachable and is
  ## lower, so the assertion is not about the fixture refusing to go.
  expect_identical(as.numeric(s2$obj$fn(c(x = 5))), -1000)
  expect_true(all(is.na(s2$obj$gr(c(x = 5)))))
})

test_that("an attempt that stops is an attempt, not the end of the fit", {
  ctl <- sternaControl()
  ## The positive control first: with a gradient that fails at an
  ## accepted point this walk raises, so what is asserted below is about
  ## the catch and not about `nlminb` being tolerant.
  s0 <- .cliffStub(die.at = 3L)
  bare <- try(suppressWarnings(
    stats::nlminb(s0$obj$par, s0$obj$fn, s0$obj$gr,
                  lower = s0$lower, upper = s0$upper)), silent = TRUE)
  expect_s3_class(attr(bare, "condition"), "error")
  expect_match(conditionMessage(attr(bare, "condition")),
               "NA/NaN gradient")

  ## Through the engine's loop the same failure is one attempt ending.
  s <- .cliffStub(die.at = 3L)
  opt <- .quiet(.sternaOptimize(s, ctl))
  expect_true(is.finite(opt$objective))
  expect_identical(opt$tries, ctl$n.restart + 1L)
  expect_gte(opt$attempts.raised, 1L)
  expect_true(any(is.na(opt$trace)))

  expect_lt(abs(unname(opt$par) - 2), 1e-6)
})

test_that("a restart begins at the last accepted point, not at the start", {
  ## Asserted where it happens rather than through convergence, because
  ## three attempts from the start would also arrive and the assertion
  ## would be about nothing. On a stop `opt$par` is the unchanged start,
  ## so writing `par <- opt$par` sends the next attempt back to the
  ## beginning and nothing downstream would show it.
  s <- .cliffStub(die.at = 3L)
  opt <- .quiet(.sternaOptimize(s, sternaControl()))
  expect_gte(opt$attempts.raised, 1L)
  expect_false(is.na(s$state$fatal.after))

  ## The first objective evaluation after the stop is the next attempt's
  ## starting point.
  resumed <- s$state$fn.at[s$state$fatal.after + 1L]
  expect_false(is.na(resumed))
  ## It is the last point whose gradient could be evaluated before the
  ## stop, and it is not where the search began.
  before <- s$state$ok.before
  expect_gt(length(before), 0L)
  expect_identical(resumed, before[length(before)])
  expect_false(isTRUE(all.equal(resumed, unname(s$obj$par))))
})

test_that("a non-gradient error is a defect and still aborts", {
  ## The filter on the catch. Without it any exception from inside the
  ## objective comes back as a fit whose `convergence$message` carries
  ## its own cause while the abort text blames the positive-definite
  ## boundary, which is the opposite of failing fast.
  s <- .cliffStub(throw.at = 3L)
  expect_error(.quiet(.sternaOptimize(s, sternaControl())),
               "objective defect in the stub")

  ## And the gradient error, on the same stub shape, does not abort. The
  ## pair is what shows the filter discriminates rather than catching
  ## nothing or everything.
  s2 <- .cliffStub(die.at = 3L)
  expect_no_error(.quiet(.sternaOptimize(s2, sternaControl())))
})

test_that("every attempt stopping is refused, not reported as a fit", {
  ## Different in kind from one attempt stopping: there is no point any
  ## attempt returned from, so this aborts with the package's own message
  ## rather than reporting a start value.
  s <- .cliffStub(start = 3)
  expect_error(.quiet(.sternaOptimize(s, sternaControl())),
               "reached a usable point")

  ## Reachable with the objective fine everywhere and every gradient
  ## failing from the first. Both of these are stops, the one above
  ## included: `nlminb` asks for the gradient at its starting point
  ## whatever the objective says.
  s2 <- .cliffStub(cliff = 1e6, die.at = 1:1000)
  err <- expect_error(.quiet(.sternaOptimize(s2, sternaControl())),
                      "reached a usable point")
  expect_match(conditionMessage(err), "could not be evaluated")

  ## And that line is conditional, which only a failure that does not
  ## stop can show. Here every objective is undefined and every gradient
  ## is fine, so `nlminb` returns a non-finite objective rather than
  ## raising, and reporting the boundary would be wrong.
  flat <- list(
    obj = list(par = c(x = 0),
               fn = function(p) NaN,
               gr = function(p) matrix(1, 1L, 1L)),
    lower = -10, upper = 10)
  err2 <- expect_error(.quiet(.sternaOptimize(flat, sternaControl())),
                       "reached a usable point")
  expect_no_match(conditionMessage(err2), "could not be evaluated")
})

test_that(".sternaStepTest survives a gradient it cannot evaluate", {
  ## What `.fitSterna()` does with the point `.sternaOptimize()` now
  ## reports. It calls this before it warns, so this raising would turn
  ## "NA/NaN gradient evaluation" into "argument is of length zero" in
  ## exactly the case the catch exists for. `TMB` returns every gradient
  ## component as NaN rather than some of them, so `which.max(abs(g))` is
  ## `integer(0)` and indexing with it gives `numeric(0)`.
  expect_length(which.max(abs(rep(NaN, 3))), 0L)

  dead <- list(fn = function(p) structure(1, logarithm = TRUE),
               gr = function(p) matrix(NaN, 1L, length(p)))
  st <- .sternaStepTest(dead, c(x = 1, y = 2))
  expect_false(st$gradient)
  expect_false(st$finite)
  expect_identical(st$jump, Inf)
  expect_identical(st$ratio, 1)
  expect_true(is.na(st$index))
  expect_true(is.na(st$parameter))

  ## A gradient with only some components bad still has a steepest
  ## direction among the rest, and must not be reported as unevaluable.
  part <- list(fn = function(p) structure(sum(unname(p)^2),
                                          logarithm = TRUE),
               gr = function(p) matrix(c(NaN, 3), 1L, 2L))
  sp <- .sternaStepTest(part, c(x = 1, y = 2))
  expect_true(sp$gradient)
  expect_identical(sp$index, 2L)
  expect_identical(sp$parameter, "y")

  ## And it is reached from the real fit's own machinery, not only from a
  ## stub: on the singular cohort the step test is called at a point
  ## whose gradient is all non-finite and returns rather than raising.
  f <- .singularFixture()
  j <- which(names(f$opt$par) == "log.eta.sd")
  p <- f$opt$par
  p[j] <- p[j] - 1e-8
  g <- suppressWarnings(as.vector(f$obj$gr(p)))
  skip_if(any(is.finite(g)),
          "the inner solve holds at this probe on this platform")
  expect_false(suppressWarnings(.sternaStepTest(f$obj, p))$gradient)
})

test_that("a non-finite gradient at the reported point still warns", {
  ## `.fitSterna()` gates its warnings on the reported gradient, and that
  ## gradient is not finite when an attempt stopped on one it could not
  ## evaluate. Written as `gnorm >= tol` the condition would be NA there
  ## and the fit would die on the test for it rather than warn, so the
  ## predicate is its own function and this is an assertion about that
  ## function and not about R's arithmetic.
  tol <- sternaControl()$grad.tol
  expect_false(.gradAlarm(tol / 10, tol))
  expect_true(.gradAlarm(tol * 10, tol))
  expect_true(.gradAlarm(1e8, tol))
  ## These three are what a `>=` gets wrong.
  expect_true(.gradAlarm(NaN, tol))
  expect_true(.gradAlarm(NA_real_, tol))
  expect_true(.gradAlarm(Inf, tol))
})
