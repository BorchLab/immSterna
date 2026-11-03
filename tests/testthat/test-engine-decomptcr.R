test_that("the control refuses anything that would stop this being a port", {
  ## Guards against known-bad forms. The faithful engine's whole value is
  ## that its quirks are deliberate, so a future tidy-up has to break
  ## loudly rather than quietly produce a different model.
  expect_error(decomptcrControl(bias.prior.scaled = TRUE), "must be .*FALSE")
  expect_error(decomptcrControl(hidden = c(64L, 64L)), "faithful engine")
  expect_error(decomptcrControl(hidden = 32L), "faithful engine")
  expect_error(decomptcrControl(inverse.length.scale = 0), "positive")
  expect_error(decomptcrControl(beta.prior = -1), "positive")
  expect_error(decomptcrControl(time.range = c(1, 1)), "increasing")

  ctl <- decomptcrControl()
  ## The applied-analysis values, read from the published notebook rather
  ## than from the Methods text, which disagrees with it.
  expect_identical(ctl$inverse.length.scale, 5)
  expect_identical(ctl$beta.prior, 1.1)
  expect_identical(ctl$hidden, c(32L, 32L))
  expect_identical(ctl$bias.prior.scaled, FALSE)
  expect_identical(ctl$max.day, 180)
  expect_identical(ctl$time.range, c(-1, 1))
  expect_identical(ctl$weight.decay, 1e-7)
  ## Named for what it is. ClippedAdam's argument is called clip_norm but
  ## its implementation is grad.clamp_(-clip_norm, clip_norm), which is an
  ## element-wise clamp and computes no norm.
  expect_identical(ctl$clip.value, 10)
  expect_null(ctl$clip.norm)
  expect_identical(ctl$lr.decay.final, 0.1)
})

test_that("an infinite observation is masked, as Pyro masks it", {
  ## Pyro's NanMaskedNormal masks on value.isfinite(), not on NaN alone.
  y <- matrix(c(1, Inf, NA, 4, -Inf, 6), nrow = 2L, ncol = 3L)
  d <- .decomptcrData(c(-1, 0, 1), y)
  expect_identical(d$nObs, 3L)
  expect_true(all(is.finite(d$y)))
  expect_setequal(d$y, c(1, 4, 6))
})

test_that("the Dirichlet term survives an underflowing softmax component", {
  ## torch applies xlogy(alpha - 1, x), which is 0 when alpha is 1 whatever
  ## x is. Multiplying log(x) by (bp - 1) instead gives 0 * -Inf = NaN, and
  ## bp = 1 is the upstream default.
  s <- .decomptcrSetup()
  p <- .pyroToDecomptcrPar(s$fx$points[[1L]]$params, s$K, s$N)
  p$beta.raw[1L, 2L] <- -1000      # exp(-1000) underflows to exactly 0
  peak <- .decomptcrPeaks(p, s$dat, s$K, s$ctl)

  one <- decomptcrControl(inverse.length.scale = s$fx$meta$inverse_length_scale,
                          beta.prior = 1)
  expect_true(is.finite(.decomptcrNll(s$dat, s$K, peak, one)(p)))

  ## Away from bp = 1 the boundary really does have zero density, and an
  ## infinite objective there is the right answer rather than a failure.
  v <- .decomptcrNll(s$dat, s$K, peak, s$ctl)(p)
  expect_true(is.infinite(v))
  expect_false(is.nan(v))
})

test_that("preprocessing reproduces the published chain", {
  ctl <- decomptcrControl()
  freq <- rbind(
    c(0.1, 0.2, 0.4, 0.9),      # three positive inside the ceiling, kept
    c(NA,  0.5, NA,  NA),       # one positive, dropped
    c(0.0, 0.3, 0.6, NA)        # a measured zero plus two positive, kept
  )
  rownames(freq) <- c("a", "b", "c")
  out <- .decomptcrPreprocess(freq, day = c(0, 5, 180, 200), ctl)

  ## The day ceiling drops the 200, and the grid is every whole day up to
  ## the last one retained.
  expect_identical(ncol(out$y), 181L)
  expect_identical(out$keep, c(a = TRUE, b = FALSE, c = TRUE))
  expect_identical(rownames(out$y), c("a", "c"))
  expect_identical(sum(!is.na(out$y)), 6L)

  ## Every clone enters the likelihood with mean exactly one, because the
  ## two divisions compose to dividing by the clone's own mean.
  ## reason: the dense grid is mostly unsampled days by construction.
  expect_equal(rowMeans(out$y, na.rm = TRUE), c(a = 1, c = 1))
  raw <- freq[c(1L, 3L), 1:3]
  expect_equal(unname(out$y[, c(1L, 6L, 181L)]),
               unname(raw / rowMeans(raw, na.rm = TRUE)))

  ## The scale divided out is the max times the mean of the rescaled row,
  ## which is the clone's own mean.
  expect_equal(unname(out$scale), unname(rowMeans(raw, na.rm = TRUE)))

  ## Days map linearly onto the internal axis.
  expect_equal(range(out$times), ctl$time.range)
  expect_length(out$times, 181L)
  expect_equal(out$times, seq(-1, 1, length.out = 181L))
})

test_that("preprocessing refuses what it cannot interpret", {
  ctl <- decomptcrControl()
  ok <- rbind(c(0.1, 0.2, 0.4), c(0.2, 0.3, 0.5))
  expect_error(.decomptcrPreprocess(ok, c(0, 1), ctl), "one whole non-negative day")
  expect_error(.decomptcrPreprocess(ok, c(0, 1, 1.5), ctl), "one whole non-negative day")
  ## Two subjects bled on the same day is ordinary; one clone measured
  ## twice on the same day is not, because the published path would add
  ## the two together.
  shared <- rbind(c(0.1, NA, 0.4), c(NA, 0.3, 0.5))
  expect_silent(.decomptcrPreprocess(shared, c(0, 0, 2), ctl, min.timepoints = 2L))
  expect_error(.decomptcrPreprocess(ok, c(0, 1, 1), ctl),
               "two measurements of the same day")
  expect_error(.decomptcrPreprocess(ok, c(200, 300, 400), ctl), "day 180")
  expect_error(.decomptcrPreprocess(as.data.frame(ok), c(0, 1, 2), ctl),
               "numeric matrix")
  ## The -1 upstream writes is a sentinel it undoes, never a value.
  bad <- ok; bad[1L, 1L] <- -1
  expect_error(.decomptcrPreprocess(bad, c(0, 1, 2), ctl), "negative")
  ## And a cohort where nothing clears the filter says so.
  thin <- rbind(c(0.1, NA, NA), c(NA, 0.2, NA))
  expect_error(.decomptcrPreprocess(thin, c(0, 1, 2), ctl), "2 or more")
})

test_that("flat observation vectors keep exactly the observed entries", {
  y <- matrix(c(1, 2, NA, 4, NA, 6), nrow = 2L, ncol = 3L)
  d <- .decomptcrData(c(-1, 0, 1), y)
  expect_identical(d$nObs, 4L)
  expect_identical(d$nClone, 2L)
  expect_identical(d$nTime, 3L)
  ## which(arr.ind) and y[keep] are both column-major; this asserts they
  ## line up rather than trusting that they do.
  expect_equal(d$y, y[cbind(d$i, d$j)])
  expect_equal(dim(d$tm), c(3L, 1L))
  expect_equal(d$ones, matrix(1, 3L, 1L))

  expect_error(.decomptcrData(c(0, 1), y), "columns")
  expect_error(.decomptcrData(c(-1, 0, 1), as.data.frame(y)), "numeric matrix")
  expect_error(.decomptcrData(c(-1, 0, 1), matrix(NA_real_, 2L, 3L)), "missing")
})

test_that("a zero is an observation and only NA is a gap", {
  y <- matrix(c(0, 2, NA, 4), nrow = 2L, ncol = 2L)
  d <- .decomptcrData(c(-1, 1), y)
  expect_identical(d$nObs, 3L)
  expect_true(0 %in% d$y)
})

test_that("the basis peak is recomputed, not assumed", {
  s <- .decomptcrSetup()
  p1 <- .pyroToDecomptcrPar(s$fx$points[[1L]]$params, s$K, s$N)
  p2 <- .pyroToDecomptcrPar(s$fx$points[[2L]]$params, s$K, s$N)
  k1 <- .decomptcrPeaks(p1, s$dat, s$K, s$ctl)
  k2 <- .decomptcrPeaks(p2, s$dat, s$K, s$ctl)
  expect_length(k1, s$K)
  expect_true(all(k1 >= 1L & k1 <= s$dat$nTime))
  ## The fixture's two points are chosen so that the peaks really move.
  ## If they ever stop moving, the next test goes vacuous.
  expect_false(identical(k1, k2))
})

test_that("a frozen argmax silently changes the answer, which is why it is data", {
  ## RTMB tapes the objective once, so an argmax inside it would be frozen
  ## at the values the tape was built from while PyTorch re-evaluates it
  ## every step. This is the largest technical hazard in the port. Here it
  ## is made to happen on purpose: evaluate the second point against the
  ## first point's peaks, as a stale tape would.
  s <- .decomptcrSetup()
  p1 <- .pyroToDecomptcrPar(s$fx$points[[1L]]$params, s$K, s$N)
  p2 <- .pyroToDecomptcrPar(s$fx$points[[2L]]$params, s$K, s$N)
  k1 <- .decomptcrPeaks(p1, s$dat, s$K, s$ctl)
  k2 <- .decomptcrPeaks(p2, s$dat, s$K, s$ctl)
  target <- s$fx$points[[2L]]$loss

  fresh <- .decomptcrNll(s$dat, s$K, k2, s$ctl)(p2)
  stale <- .decomptcrNll(s$dat, s$K, k1, s$ctl)(p2)

  expect_lt(abs(fresh - target) / abs(target), 1e-12)
  expect_gt(abs(stale - target) / abs(target), 1e-8)
})

test_that("indexing the peak is the same value as taking the maximum", {
  s <- .decomptcrSetup()
  p <- .pyroToDecomptcrPar(s$fx$points[[2L]]$params, s$K, s$N)
  peak <- .decomptcrPeaks(p, s$dat, s$K, s$ctl)
  for (k in seq_len(s$K)) {
    L <- .decomptcrLayers(p, k, 32L)
    bk <- as.vector(.decomptcrNet(s$dat$tm, s$dat$ones, L$A1, L$b1,
                                  L$A2, L$b2, L$A3, L$b3))
    expect_identical(bk[peak[k]], max(bk))
    ## sigmoid output, so strictly inside the unit interval
    expect_gt(min(bk), 0)
    expect_lt(max(bk), 1)
  }
})

test_that("runSterna keeps the two engines' settings apart", {
  tr <- .toySim(K = 2L)
  ## The faithful model has no penalty on its basis, only a normal prior
  ## on the network weights. Accepting lambda and ignoring it would hide
  ## that the two engines are not the same model.
  expect_error(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         engine = "decomptcr"),
               "does not apply")
  expect_error(runSterna(tr, n.basis = 2L, seed = 1L, engine = "decomptcr",
                         control = sternaControl()),
               "decomptcrControl")
  expect_error(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         control = decomptcrControl()),
               "sternaControl")
  ## lambda is still required for the engine that has one.
  expect_error(runSterna(tr, n.basis = 2L, seed = 1L), "lambda")
  ## And a seed is required for both.
  expect_error(runSterna(tr, n.basis = 2L, engine = "decomptcr"), "seed")
})

test_that("the faithful engine fits end to end", {
  tr <- .hush(simulateTrajectories(n.group = 3L, n.clone = 20L, K = 2L,
                                   times = c(0, 3, 7, 14), seed = 1L))
  ctl <- decomptcrControl(n.iter = 5L)
  fit <- .hush(runSterna(tr, n.basis = 2L, seed = 1L, engine = "decomptcr",
                         control = ctl))

  expect_true(methods::validObject(fit))
  expect_identical(fit@engine, "decomptcr")
  expect_identical(fit@methodVersion, .methodVersion("fit.decomptcr"))
  expect_identical(fit@K, 2L)
  expect_identical(fit@basisSpec$type, "decomptcr")
  ## One row per component, holding that component's whole network.
  expect_equal(dim(fit@basisPar), c(2L, 32L + 32L + 1024L + 32L + 32L + 1L))
  ## beta is the simplex shape; the published weights are beta times scale,
  ## which is neither a shape nor a size, so the two are stored apart.
  expect_equal(rowSums(fit@beta), stats::setNames(rep(1, nrow(fit@beta)),
                                                  rownames(fit@beta)))
  expect_true(all(fit@scale > 0))
  ## No convergence check upstream, so none here, and the trace is kept.
  expect_true(is.na(fit@convergence$status))
  expect_length(fit@convergence$trace, 5L)
  expect_identical(fit@dispersion, NA_real_)
  expect_message(show(fit), "decomptcr")

  ## The day grid runs from zero to the last day inside the ceiling.
  expect_identical(fit@basisSpec$n.time, 15L)
  b <- basisCurves(fit, times = c(0, 7, 14))
  expect_equal(dim(b), c(3L, 2L))
  expect_gt(min(b), 0)
  ## Each component peaks at one over the fitted grid, by construction.
  expect_equal(max(basisCurves(fit)), 1, tolerance = 1e-5)
  expect_error(basisCurves(fit, times = 15), "outside the fitted grid")

  bt <- basisCurves(fit, times = c(0, 7), export.table = TRUE)
  expect_identical(unique(bt$method_version), .methodVersion("fit.decomptcr"))
  wt <- cloneWeights(fit, export.table = TRUE)
  expect_identical(unique(wt$method_version), .methodVersion("fit.decomptcr"))

  ## Reproducible from its seed.
  again <- .hush(runSterna(tr, n.basis = 2L, seed = 1L, engine = "decomptcr",
                           control = ctl))
  expect_equal(again@basisPar, fit@basisPar)
})

test_that("the faithful engine refuses time it cannot put on a day grid", {
  tr <- .hush(simulateTrajectories(n.group = 3L, n.clone = 12L, K = 2L,
                                   times = c(0, 3, 7), seed = 1L))
  SummarizedExperiment::colData(tr)$time <-
    SummarizedExperiment::colData(tr)$time + 0.5
  expect_error(.hush(runSterna(tr, n.basis = 2L, seed = 1L,
                               engine = "decomptcr",
                               control = decomptcrControl(n.iter = 2L))),
               "whole non-negative days")
})

test_that("ClippedAdam reproduces Pyro's optimizer step for step", {
  ## The published fit cannot be reproduced end to end, because AutoDelta
  ## initializes from draws and two RNG streams give two answers. Starting
  ## both optimizers from the SAME point removes that, and what is left is
  ## the optimizer: the learning-rate decay, the element-wise clamp, the L2
  ## weight decay and Adam's moments.
  s <- .decomptcrSetup()
  op <- s$fx$optimizer
  ctl <- decomptcrControl(
    inverse.length.scale = s$fx$meta$inverse_length_scale,
    beta.prior = s$fx$meta$beta_prior, lr = op$lr,
    weight.decay = op$weight.decay, clip.value = op$clip.value,
    betas = op$betas, eps = op$eps, n.iter = op$n.iter.for.lrd
  )
  expect_equal(ctl$lr.decay.final^(1 / ctl$n.iter), op$lrd)

  p0 <- .pyroToDecomptcrPar(s$fx$points[[1L]]$params, s$K, s$N)
  r <- .decomptcrOptimize(s$dat, s$K, p0, ctl, op$lrd, op$n.steps)

  ## The loss recorded before each step, as svi.step() returns it.
  expect_length(r$losses, op$n.steps)
  expect_lt(max(abs(r$losses - op$losses) / abs(op$losses)), 1e-12)
  ## Monotone here, which is worth asserting so a broken sign shows up.
  expect_true(all(diff(r$losses) < 0))
  expect_equal(r$peaks, op$peaks)

  for (sn in names(op$params.after)) {
    rr <- .decomptcrOptimize(s$dat, s$K, p0, ctl, op$lrd, as.integer(sn))
    want <- unlist(lapply(.pyroToDecomptcrPar(op$params.after[[sn]], s$K, s$N),
                          as.vector), use.names = FALSE)
    got <- unlist(lapply(rr$par, as.vector), use.names = FALSE)
    sc <- max(abs(want))
    expect_lt(max(abs(got - want)) / sc, 1e-12)
    big <- abs(want) > 1e-6 * sc
    expect_lt(max(abs((got[big] - want[big]) / want[big])), 1e-9)
  }
})

test_that("the optimizer's four easy-to-miss details are the published ones", {
  ctl <- decomptcrControl(lr = 1, weight.decay = 0, clip.value = 10,
                          betas = c(0.9, 0.999), eps = 1e-8)
  st <- .clippedAdamState(3L)

  ## The rate decays at the START of the step, so the first update already
  ## uses lr * lrd rather than lr.
  a <- .clippedAdamStep(rep(0, 3L), c(1, 1, 1), st, ctl, 0.5)
  expect_equal(a$state$lr, 0.5)
  expect_equal(a$state$step, 1L)

  ## The clamp is element-wise, so a gradient of 100 and a gradient of 10
  ## give the same step, while a norm clip would not.
  big <- .clippedAdamStep(rep(0, 3L), c(100, -100, 1), st, ctl, 1)
  at <- .clippedAdamStep(rep(0, 3L), c(10, -10, 1), st, ctl, 1)
  expect_equal(big$par, at$par)
  expect_equal(big$par[1L], -big$par[2L])
  ## The third component is untouched by the clamp but still moves, which a
  ## per-tensor norm clip would have rescaled toward zero. Adam normalizes
  ## by its own second moment, so the two steps are the same size up to the
  ## epsilon in the denominator, which is relatively larger for the smaller
  ## gradient.
  expect_gt(abs(big$par[3L]), 0)
  expect_equal(abs(big$par[3L]), abs(big$par[1L]), tolerance = 1e-5)

  ## Weight decay is added after the clamp, so it is never clipped.
  wd <- decomptcrControl(lr = 1, weight.decay = 1, clip.value = 1e-12,
                         betas = c(0.9, 0.999), eps = 1e-8)
  z <- .clippedAdamStep(c(5, 0, 0), c(0, 0, 0), .clippedAdamState(3L), wd, 1)
  expect_lt(z$par[1L], 5)
  expect_equal(z$par[2L], 0)
})

test_that("the loop re-tapes when a peak moves and leaves a consistent tape", {
  s <- .decomptcrSetup()
  ## A larger step than the published one, chosen so the peaks actually
  ## move. At the published settings they do not move on this fixture,
  ## which is why the stale-peak test above constructs the hazard directly.
  ctl <- decomptcrControl(inverse.length.scale = s$fx$meta$inverse_length_scale,
                          beta.prior = s$fx$meta$beta_prior, lr = 0.05,
                          n.iter = 10L)
  p0 <- .pyroToDecomptcrPar(s$fx$points[[2L]]$params, s$K, s$N)
  r <- .decomptcrOptimize(s$dat, s$K, p0, ctl, ctl$lr.decay.final^(1 / 10L), 10L)

  expect_gt(r$retapes, 0L)
  ## The invariant a stale tape breaks: the peak the tape was built from is
  ## still the peak of the parameters it left behind.
  expect_identical(r$peak, .decomptcrPeaks(r$par, s$dat, s$K, ctl))
  expect_identical(r$peak, as.integer(r$peaks[nrow(r$peaks), ]))
  expect_true(all(diff(r$losses) < 0))
})

test_that("initial values match Pyro's, where Pyro's are deterministic", {
  ctl <- decomptcrControl()
  set.seed(1)
  p <- .decomptcrSizeClones(.decomptcrInit(4L, ctl), 6L, 4L)
  ## init_to_median falls back to init_to_feasible for the Dirichlet,
  ## because a median is undefined for a multivariate distribution, and
  ## lands on the uniform simplex point every time. Stored through
  ## SoftmaxTransform's inverse that is log(1/K) in every cell.
  expect_equal(p$beta.raw, matrix(log(1 / 4), 6L, 4L))
  ## gene_scale and std are ordinary pyro.params initialized to zero.
  expect_equal(p$gene.scale, numeric(6L))
  expect_equal(p$std.raw, numeric(6L))
  expect_equal(dim(p$W2), c(4L * 32L, 32L))
  expect_equal(dim(p$b3), c(4L, 1L))

  ## The network draws are the median of 15 prior samples, so they scale
  ## with the prior and the weights are far wider than the biases.
  set.seed(2); a <- .decomptcrInit(4L, ctl)
  set.seed(2); b <- .decomptcrInit(4L, ctl)
  expect_equal(a$W1, b$W1)
  expect_gt(stats::sd(a$W1), stats::sd(a$b1))
})

test_that("basis parameters survive a round trip through the fit object", {
  s <- .decomptcrSetup()
  p <- .pyroToDecomptcrPar(s$fx$points[[1L]]$params, s$K, s$N)
  packed <- .decomptcrPackBasis(p, s$K, 32L)
  expect_equal(dim(packed), c(s$K, 32L + 32L + 1024L + 32L + 32L + 1L))
  back <- .decomptcrUnpackBasis(packed, 32L)
  for (nm in c("W1", "b1", "W2", "b2", "W3", "b3")) {
    expect_equal(back[[nm]], p[[nm]], info = nm)
  }
})
