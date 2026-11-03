test_that("the negative binomial term matches stats::dnbinom", {
  set.seed(11)
  y <- c(0L, 1L, 3L, 17L, 400L)
  for (theta in c(0.05, 1, 20, 1e4)) {
    for (mu in c(1e-8, 1e-3, 1, 50, 1e5)) {
      expect_equal(
        .dnbinomLog(y, rep(log(mu), length(y)), theta, lgamma(y + 1)),
        stats::dnbinom(y, size = theta, mu = mu, log = TRUE),
        tolerance = 1e-10,
        info = sprintf("theta=%g mu=%g", theta, mu)
      )
    }
  }
})

test_that("the censored term matches stats::pnbinom", {
  q <- c(0, 1, 4, 20)
  for (theta in c(0.3, 7, 500)) {
    mu <- c(0.01, 0.5, 9, 300)
    expect_equal(.pnbinomLog(q, log(mu), theta),
                 stats::pnbinom(q, size = theta, mu = mu, log.p = TRUE),
                 tolerance = 1e-9, info = sprintf("theta=%g", theta))
  }
})

test_that("an underflowing mean does not produce a non-finite density", {
  ## This is the reason the objective works on the log scale. On the
  ## linear scale exp(-800) is exactly zero and y * log(0) is -Inf.
  v <- .dnbinomLog(c(0, 2), c(-800, -800), 10, lgamma(c(0, 2) + 1))
  expect_true(all(is.finite(v)))
  expect_equal(v[1L], 0, tolerance = 1e-12)
})

test_that("centering makes every row sum to zero and survives taping", {
  lg <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12), 3L, 4L)
  expect_equal(rowSums(.centerRows(lg)), rep(0, 3L))
  f <- function(p) sum(.centerRows(p$lg) * matrix(seq_len(12L), 3L, 4L))
  obj <- RTMB::MakeADFun(f, list(lg = matrix(0, 3L, 4L)), silent = TRUE)
  expect_equal(obj$fn(as.vector(lg)), f(list(lg = lg)))
})

test_that("softmax weights lie on the simplex", {
  eta <- matrix(stats::rnorm(40L, 0, 3), 10L, 4L)
  w <- .softmaxWeights(eta, 5L)
  expect_equal(dim(w), c(10L, 5L))
  expect_equal(rowSums(w), rep(1, 10L))
  expect_gt(min(w), 0)
  ## The reference column is the one left out of eta.
  expect_equal(w[, 5L], 1 / (1 + rowSums(exp(eta))))
  expect_equal(.softmaxWeights(eta, 1L), matrix(1, 10L, 1L))
})

test_that("the taped objective equals a plain evaluation of the same function", {
  tr <- .toySim(K = 2L)
  built <- .hush(.sternaADFun(tr, 2L, 0.1, 5L, sternaControl(), random = FALSE))
  pl <- built$obj$env$parList(built$obj$par, built$obj$par)
  expect_equal(built$obj$fn(built$obj$par), .sternaNll(built$dat, 2L)(pl))
})

test_that("the tape gradient matches numDeriv", {
  skip_if_not_installed("numDeriv")
  tr <- .toySim(K = 2L)
  built <- .hush(.sternaADFun(tr, 2L, 0.1, 5L, sternaControl(), random = FALSE))
  p <- built$obj$par
  ga <- as.vector(built$obj$gr(p))
  gn <- numDeriv::grad(function(z) built$obj$fn(z), p)

  ## Scaled-absolute first. A bare relative threshold is flaky because
  ## gradient components pass through zero.
  sc <- max(abs(gn))
  expect_lt(max(abs(ga - gn)) / sc, 1e-6)
  ## Relative error only where the component is big enough to have one.
  big <- abs(gn) > 1e-3 * sc
  expect_true(any(big))
  expect_lt(max(abs((ga[big] - gn[big]) / gn[big])), 1e-5)
})

test_that("the Laplace gradient matches numDeriv at the starting point", {
  skip_if_not_installed("numDeriv")
  tr <- .toySim(K = 2L)
  built <- .hush(.sternaADFun(tr, 2L, 0.1, 5L, sternaControl(), random = TRUE))
  p <- built$obj$par
  ga <- as.vector(built$obj$gr(p))
  gn <- numDeriv::grad(function(z) built$obj$fn(z), p)
  sc <- max(abs(gn))
  expect_lt(max(abs(ga - gn)) / sc, 1e-4)
})

test_that("sternaControl validates what it is given", {
  expect_error(sternaControl(dispersion = "pearson"), "should be")
  expect_error(sternaControl(dispersion = -1), "positive number")
  expect_error(sternaControl(init.jitter = 0), "positive finite")
  expect_error(sternaControl(sd.bound = c(2, 1)), "increasing")
  expect_error(sternaControl(theta.bound = 1), "two finite")
  expect_type(sternaControl(dispersion = 12), "list")
  expect_identical(sternaControl()$dispersion, "estimate")
})

test_that("a clone that was never seen is named, not quietly fitted", {
  tr <- .toySim(K = 2L)
  SummarizedExperiment::assay(tr, "count")[1L, ] <- 0
  expect_error(.hush(.sternaADFun(tr, 2L, 0.1, 1L, sternaControl())),
               "no positive count")
})

test_that("a detection floor is validated rather than assumed", {
  tr <- .toySim(K = 2L)
  SummarizedExperiment::colData(tr)$floor <- 3
  tr@floorVar <- "floor"
  spec <- .psplineSpec(range(SummarizedExperiment::colData(tr)$time), 10L)
  ## A positive count below the floor contradicts the floor.
  expect_error(.sternaData(tr, spec, 1), "below the detection floor")

  SummarizedExperiment::colData(tr)$floor <- 0.5
  expect_error(.sternaData(tr, spec, 1), "whole number")

  SummarizedExperiment::colData(tr)$floor <- 1
  d <- .sternaData(tr, spec, 1)
  ## A floor of one censors nothing, because zero is then a real zero.
  expect_length(d$cens, 0L)
})

test_that("a floor above one moves zeros into the censored term", {
  tr <- .toySim(K = 2L)
  cnt <- SummarizedExperiment::assay(tr, "count")
  cnt[cnt > 0 & cnt < 4] <- 4
  SummarizedExperiment::assay(tr, "count") <- cnt
  SummarizedExperiment::colData(tr)$floor <- 4
  tr@floorVar <- "floor"
  spec <- .psplineSpec(range(SummarizedExperiment::colData(tr)$time), 10L)
  d <- .sternaData(tr, spec, 1)
  expect_gt(length(d$cens), 0L)
  expect_true(all(d$count[d$cens] == 0))
  expect_true(all(d$cens.q == 3))
  expect_length(intersect(d$obs, d$cens), 0L)
})

test_that("the negative binomial tail does not underflow", {
  ## It did. `.pnbinomLog()` was `log(pbeta(theta / (theta + mu), theta,
  ## q + 1))`, which is the right identity and an implementation with a
  ## cliff: `pbeta` reaches exactly zero once its first argument drops
  ## below roughly `1e-308^(1/theta)`, so a large expected count at a
  ## censored cell gave `log(0)`, the gradient became `NaN`, and the fit
  ## died reporting only "NA/NaN gradient evaluation". Measured at
  ## `theta = 20` and `q = 2`, the old form was correct to `log.mu = 40`
  ## and returned `-Inf` at 45 where the answer is -834.64.
  ##
  ## A real fit hit it: 180 clones at depth 3e5 with a detection floor of
  ## three. Nothing in the suite had a floor and a deep cohort at once,
  ## which is why it sat there.
  for (th in c(0.5, 2, 20, 200, 1e4)) {
    for (lmu in c(-5, 0, 5, 20, 40, 45, 60, 100)) {
      q <- c(1L, 2L, 5L)
      mine <- .pnbinomLog(q, rep(lmu, length(q)), th)
      ref <- stats::pnbinom(q, size = th, mu = exp(lmu), log.p = TRUE)
      lab <- sprintf("theta=%g log.mu=%g", th, lmu)
      ## Finite everywhere, which is the property that was missing.
      expect_true(all(is.finite(mine)), label = lab)
      ## And right, against an implementation that shares no code.
      expect_lt(max(abs(mine - ref) / pmax(abs(ref), 1)), 1e-10, label = lab)
    }
  }
  ## The per-observation limits are respected, not a common maximum.
  q <- c(1L, 2L, 5L)
  got <- .pnbinomLog(q, rep(3, 3L), 20)
  hand <- vapply(q, function(qq) {
    log(sum(stats::dnbinom(0:qq, size = 20, mu = exp(3))))
  }, numeric(1L))
  expect_equal(got, hand, tolerance = 1e-12)
})
