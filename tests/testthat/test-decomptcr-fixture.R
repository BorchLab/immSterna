## The faithful engine against the published Pyro model.
##
## Final fits cannot be compared: Adam from two RNG streams lands in
## different local optima, and the published notebook's fitting cell is
## commented out in favor of a checkpoint, so the figure cannot be
## regenerated upstream either. The pointwise joint log density and its
## gradient are the right invariant, and they are exact.
##
## The objective is the Trace_ELBO loss under an AutoDelta guide, which is
## minus the joint log density at the point: the Delta guide contributes
## zero and no log-abs-det-Jacobian is added.

test_that("the fixture is what it claims to be", {
  fx <- .decomptcrFixture()
  expect_identical(fx$meta$guide, "AutoDelta")
  expect_identical(fx$meta$elbo, "Trace_ELBO")
  ## Pyro's parameter store transforms with transform_to, not biject_to,
  ## so the simplex site is softmax over K reals rather than stick-breaking
  ## over K - 1. The port's gradient depends on which.
  expect_identical(fx$meta$simplex_transform, "SoftmaxTransform")
  expect_false(fx$meta$jacobian_in_objective)
  expect_identical(fx$meta$pyro, "1.9.1")
  expect_length(fx$points, 2L)
  expect_equal(dim(fx$y), c(fx$meta$n_clone, fx$meta$n_time))
  expect_gt(sum(is.na(fx$y)), 0L)
  ## A measured zero is an ordinary observation here, not a mask.
  expect_true(any(fx$y == 0, na.rm = TRUE))
})

test_that("the optimizer trace is what it claims to be", {
  op <- .decomptcrFixture()$optimizer
  ## The published optimizer settings.
  expect_identical(op$lr, 1e-2)
  expect_identical(op$weight.decay, 1e-7)
  expect_identical(op$clip.value, 10)
  expect_identical(op$betas, c(0.9, 0.999))
  expect_equal(op$lrd, 0.1^(1 / op$n.iter.for.lrd))
  expect_identical(op$n.iter.for.lrd, 100L)
  expect_length(op$losses, op$n.steps)
  ## One row of peaks per state, starting before the first step.
  expect_equal(nrow(op$peaks), op$n.steps + 1L)
  expect_setequal(names(op$params.after), c("1", "10"))
})

test_that("the objective matches Pyro at every fixture point", {
  s <- .decomptcrSetup()
  for (pt in s$fx$points) {
    p <- .pyroToDecomptcrPar(pt$params, s$K, s$N)
    peak <- .decomptcrPeaks(p, s$dat, s$K, s$ctl)
    v <- .decomptcrNll(s$dat, s$K, peak, s$ctl)(p)
    expect_lt(abs(v - pt$loss) / abs(pt$loss), 1e-12)
  }
})

test_that("the gradient matches Pyro at every fixture point", {
  s <- .decomptcrSetup()
  for (pt in s$fx$points) {
    p <- .pyroToDecomptcrPar(pt$params, s$K, s$N)
    peak <- .decomptcrPeaks(p, s$dat, s$K, s$ctl)
    obj <- RTMB::MakeADFun(.decomptcrNll(s$dat, s$K, peak, s$ctl), p, silent = TRUE)

    ga <- as.vector(obj$gr(obj$par))
    gp <- unlist(lapply(.pyroToDecomptcrPar(pt$grads, s$K, s$N), as.vector),
                 use.names = FALSE)
    expect_length(ga, length(gp))
    expect_gt(length(ga), 3000L)

    ## Scaled-absolute first, then relative only above a magnitude floor.
    ## A bare relative threshold is flaky because gradient components pass
    ## through zero, and a few thousand of them here do.
    sc <- max(abs(gp))
    expect_lt(max(abs(ga - gp)) / sc, 1e-12)
    big <- abs(gp) > 1e-6 * sc
    expect_gt(sum(big), 1000L)
    expect_lt(max(abs((ga[big] - gp[big]) / gp[big])), 1e-9)
  }
})

test_that("the taped objective equals a plain evaluation of the same function", {
  s <- .decomptcrSetup()
  pt <- s$fx$points[[1L]]
  p <- .pyroToDecomptcrPar(pt$params, s$K, s$N)
  peak <- .decomptcrPeaks(p, s$dat, s$K, s$ctl)
  f <- .decomptcrNll(s$dat, s$K, peak, s$ctl)
  obj <- RTMB::MakeADFun(f, p, silent = TRUE)
  expect_equal(obj$fn(obj$par), f(p), tolerance = 1e-12)
})

test_that("the published path ran in single precision, and that is recorded", {
  ## Not a tolerance to meet, a fact to carry. The published model used
  ## torch's default float32, so the upstream objective itself is only
  ## good to about seven digits. Anything citing a DecompTCR number has to
  ## know that before quoting it to more.
  fx <- .decomptcrFixture()
  for (pt in fx$points) {
    rel <- abs(pt$loss.float32 - pt$loss) / abs(pt$loss)
    expect_gt(rel, 1e-10)
    expect_lt(rel, 1e-6)
  }
})
