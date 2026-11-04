## The beta-binomial observation model.
##
## Three separable claims, and they need different kinds of check. That
## the density is the beta-binomial is an oracle question, answered
## against `VGAM`, which shares no code with this. That the tape
## differentiates it correctly is answered against `numDeriv`. That it is
## not the right default is a measurement, and it is recorded here so that
## making it the default has to break something.

test_that("the log density is the beta-binomial", {
  skip_if_not_installed("VGAM")
  ## Across depths spanning five orders, frequencies spanning five, and
  ## concentrations from far below the depth to far above it, because the
  ## parameter is not scale-free and the regimes behave differently.
  grid <- expand.grid(n = c(10, 1000, 3e5), mu = c(1e-5, 2e-4, 0.01, 0.3, 0.9),
                      phi = c(0.5, 5, 50, 1e4))
  worst <- 0
  for (i in seq_len(nrow(grid))) {
    n <- grid$n[i]
    mu <- grid$mu[i]
    phi <- grid$phi[i]
    ## Zero, the mode, past the mode, and the ceiling, which is the one
    ## place the two divergent gamma terms cancel.
    y <- unique(pmin(n, c(0, 1, 2, round(n * mu), round(n * mu) + 3, n)))
    mine <- .dbetabinomLog(y, log(mu), n, phi, lchoose(n, y))
    theirs <- VGAM::dbetabinom.ab(y, size = n, shape1 = mu * phi,
                                  shape2 = (1 - mu) * phi, log = TRUE)
    d <- max(abs(mine - theirs) / pmax(abs(theirs), 1))
    if (is.finite(d)) worst <- max(worst, d)
  }
  ## Scaled absolute, because a log density passes through zero.
  expect_lt(worst, 1e-8)
})

test_that("it is a distribution, with the moments it claims", {
  ## An oracle says it matches another implementation. This says it is a
  ## probability distribution at all, and that the mean and variance are
  ## the ones the parameterization promises, which is what makes `phi`
  ## interpretable as a concentration.
  for (cfg in list(c(20, 0.3, 2), c(50, 0.05, 30), c(200, 0.01, 500))) {
    n <- cfg[1L]
    mu <- cfg[2L]
    phi <- cfg[3L]
    d <- exp(.dbetabinomLog(0:n, log(mu), n, phi, lchoose(n, 0:n)))
    lab <- sprintf("n=%d mu=%g phi=%g", n, mu, phi)
    expect_equal(sum(d), 1, tolerance = 1e-10, info = lab)
    expect_equal(sum((0:n) * d), n * mu, tolerance = 1e-8, info = lab)
    expect_equal(sum((0:n)^2 * d) - (n * mu)^2,
                 n * mu * (1 - mu) * (n + phi) / (1 + phi),
                 tolerance = 1e-6, info = lab)
  }
})

test_that("the lower tail is the sum it is meant to be", {
  skip_if_not_installed("VGAM")
  ## `if (is.finite(d))` used to guard the comparison, and it dropped 2
  ## of these 36 cells: exactly the two whose tails run past the point
  ## where `VGAM` underflows to zero on the linear scale. Those are the
  ## cells that test the one property this function exists for, so a
  ## straight `VGAM` passthrough scored 8.8e-15 against the threshold and
  ## would have passed. The same underflow on the negative binomial side
  ## killed a real fit.
  ##
  ## So finiteness is asserted everywhere and agreement only where the
  ## reference is finite, with a count of how many cells each applies to
  ## so neither can quietly become empty.
  worst <- 0
  n.compared <- 0L
  n.beyond <- 0L
  for (n in c(50, 5000, 3e5)) {
    for (mu in c(1e-5, 2e-4, 0.01, 0.2)) {
      for (phi in c(2, 50, 1e4)) {
        q <- c(1L, 2L, 4L, 7L)
        lcj <- outer(rep(n, length(q)), 0:max(q), lchoose)
        mine <- .pbetabinomLog(q, rep(log(mu), length(q)),
                               rep(n, length(q)), phi, lcj)
        theirs <- log(VGAM::pbetabinom.ab(q, size = n, shape1 = mu * phi,
                                          shape2 = (1 - mu) * phi))
        lab <- sprintf("n=%g mu=%g phi=%g", n, mu, phi)
        ## Finite for every cell. A reference that underflows does not
        ## excuse an implementation that does.
        expect_true(all(is.finite(mine)), label = lab)
        ## Monotone in the upper limit, which holds wherever the
        ## reference can go and beyond it.
        expect_true(all(diff(mine) >= -1e-12), label = lab)
        ok <- is.finite(theirs)
        n.beyond <- n.beyond + sum(!ok)
        if (any(ok)) {
          n.compared <- n.compared + sum(ok)
          worst <- max(worst, max(abs(mine[ok] - theirs[ok]) /
                                    pmax(abs(theirs[ok]), 1)))
        }
      }
    }
  }
  expect_lt(worst, 1e-8)
  ## Both populations are non-empty, so neither assertion is vacuous.
  expect_gt(n.compared, 100L)
  expect_gt(n.beyond, 0L)
  cat(sprintf("\n  tail oracle: %d cells compared against VGAM, %d beyond its reach\n",
              n.compared, n.beyond))
})

test_that("the masked sum is per-observation, not a common upper limit", {
  ## The tail is summed over a fixed `0:max(q)` with a data mask, because
  ## the number of terms has to be fixed when the tape is built. So the
  ## thing to check is that each observation still gets its own limit and
  ## not the largest one.
  n <- rep(1e4, 4L)
  q <- c(1L, 2L, 4L, 7L)
  mu <- c(1e-4, 5e-4, 1e-3, 2e-3)
  got <- .pbetabinomLog(q, log(mu), n, 500, outer(n, 0:max(q), lchoose))
  hand <- vapply(seq_along(q), function(i) {
    log(sum(exp(.dbetabinomLog(0:q[i], log(mu[i]), n[i], 500,
                               lchoose(n[i], 0:q[i])))))
  }, numeric(1L))
  expect_equal(got, hand, tolerance = 1e-14)
  ## And a common limit would be a different answer, so the check has
  ## something in it.
  flat <- .pbetabinomLog(rep(max(q), 4L), log(mu), n, 500,
                         outer(n, 0:max(q), lchoose))
  expect_false(isTRUE(all.equal(got, flat)))
})

test_that("the tape differentiates it", {
  skip_if_not_installed("numDeriv")
  f <- function(par, y, n, lc) sum(.dbetabinomLog(y, par[1L], n, exp(par[2L]), lc))
  for (cfg in list(list(n = 1e4, mu = 2e-4, phi = 300),
                   list(n = 3e5, mu = 1e-5, phi = 5e4),
                   list(n = 200, mu = 0.3, phi = 8))) {
    y <- withr::with_seed(2L, stats::rbinom(40L, cfg$n, cfg$mu))
    nn <- rep(cfg$n, 40L)
    lc <- lchoose(nn, y)
    par <- c(log(cfg$mu), log(cfg$phi))
    an <- numDeriv::grad(f, par, y = y, n = nn, lc = lc)
    tg <- RTMB::MakeTape(function(pp) f(pp, y, nn, lc), par)$jacobian(par)
    ## Scaled absolute, per the house rule: a gradient component passes
    ## through zero and a bare relative threshold is flaky there.
    expect_lt(max(abs(tg - an) / pmax(abs(an), 1)), 1e-5,
              label = sprintf("n=%g mu=%g phi=%g", cfg$n, cfg$mu, cfg$phi))
  }
})

test_that("the boundary at one is a barrier, and the ceiling is not", {
  ## The reason there is no clamp. As the expected frequency goes to one,
  ## `b = (1 - mu) * phi` goes to zero, `lgamma(b)` diverges, and the log
  ## density goes to minus infinity. The constraint enforces itself,
  ## smoothly, from inside the likelihood.
  n <- 1000
  phi <- 50
  ld <- vapply(c(0.5, 0.9, 0.99, 0.999, 1 - 1e-6), function(mu) {
    .dbetabinomLog(3, log(mu), n, phi, lchoose(n, 3))
  }, numeric(1L))
  expect_true(all(diff(ld) < 0))
  expect_lt(ld[length(ld)], -100)

  ## Except at `y = n`, where the two divergent terms cancel exactly and
  ## the density is finite, which is correct: all the mass goes there.
  at.n <- vapply(c(0.9, 0.999, 1 - 1e-9), function(mu) {
    .dbetabinomLog(n, log(mu), n, phi, lchoose(n, n))
  }, numeric(1L))
  expect_true(all(is.finite(at.n)))
  expect_true(all(diff(at.n) > 0))
  expect_lt(abs(at.n[length(at.n)]), 1e-5)
})

test_that("the domain check reports rather than clamps", {
  expect_true(.betabinomDomain(log(c(1e-4, 0.5, 0.99)))$ok)
  bad <- .betabinomDomain(log(c(1e-4, 1.0, 2.0)))
  expect_false(bad$ok)
  expect_identical(bad$n.bad, 2L)
  expect_equal(bad$max.log.p, log(2))
  ## A non-finite frequency is outside the domain too, not merely odd.
  expect_false(.betabinomDomain(c(-1, NaN))$ok)
  expect_false(.betabinomDomain(c(-1, Inf))$ok)
})

test_that("a count above its depth is an error here and not under nbinom", {
  ## The contract the two models do not share. Drawing a count out of a
  ## depth makes a count above the depth impossible, where a negative
  ## binomial treats the depth as an offset and merely finds it
  ## improbable. So the refusal belongs to this path only.
  tr <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 10L, K = 2L,
                                    times = c(0, 30, 90, 180), seed = 1L,
                                    ragged = FALSE))
  cd <- SummarizedExperiment::colData(tr)
  cd[[tr@depthVar]] <- rep(2, ncol(tr))
  SummarizedExperiment::colData(tr) <- cd
  expect_error(
    runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
              control = sternaControl(likelihood = "beta-binomial")),
    "count above the sample's depth")
  ## And the same data fits under the default, which is the contrast.
  expect_s4_class(.hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L)),
                  "SternaFit")
})

test_that("the default is the negative binomial", {
  ## A guard. The beta-binomial is exact for a count out of a depth, which
  ## is a real argument for it, and the reasons it is not the default are
  ## measured in the test below. Changing the default has to be deliberate.
  expect_identical(eval(formals(sternaControl)$likelihood)[[1L]], "nbinom")
  expect_identical(sternaControl()$likelihood, "nbinom")
  expect_identical(sternaControl(likelihood = "beta-binomial")$likelihood,
                   "beta-binomial")
  expect_error(sternaControl(likelihood = "betabinom"), "should be one of")
})

test_that("a beta-binomial fit converges and says which model it is", {
  tr <- .quiet(simulateTrajectories(n.group = 8L, n.clone = 40L, K = 2L,
                                    times = c(0, 14, 30, 60, 90, 180),
                                    theta = 20, ragged = FALSE, seed = 1L))
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         control = sternaControl(likelihood = "beta-binomial")))
  expect_s4_class(fit, "SternaFit")
  expect_identical(fit@convergence$status, 0L)
  expect_lt(fit@convergence$gradient.norm, 1e-2)
  expect_identical(fit@config$likelihood, "beta-binomial")

  ## A different observation model is a different statistic. `theta` and
  ## `phi` are not the same quantity and a weight from one fit is not
  ## comparable with a weight from the other, so the stamp has to differ.
  expect_identical(fit@methodVersion, "sterna.bb.fit/1")
  nb <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L))
  expect_identical(nb@methodVersion, "sterna.fit/1")
  expect_false(identical(fit@methodVersion, nb@methodVersion))
  expect_identical(unique(cloneWeights(fit, export.table = TRUE)$method_version),
                   "sterna.bb.fit/1")

  ## `phi` is of order the depth, not of order ten. That is the whole
  ## content of "not scale-free", and a fit that came back with a
  ## negative binomial's `theta` would mean the start was never left.
  expect_gt(fit@dispersion, 1e3)
})

test_that("recovery holds under data the beta-binomial actually generated", {
  ## Generated from the beta-binomial and fitted with it, so the basis is
  ## the only thing being asked about. Without this the path could be
  ## self-consistent and still wrong about the mean structure.
  skip_if_not_installed("VGAM")
  skip_if_not_installed("clue")
  times <- c(0, 14, 30, 60, 90, 180)
  s <- .ciSim(8L, 200L, 2L, times, seed = 11L, likelihood = "beta-binomial")
  fit <- .hush(runSterna(s$tr, n.basis = 2L, lambda = 1, seed = 1L,
                         control = sternaControl(likelihood = "beta-binomial")))
  grid <- seq(min(times), max(times), length.out = 64L)
  truth <- .evalBasis(s$spec, .centerRows(s$psi$log.gamma), grid)
  got <- basisCurves(fit, times = grid)
  m <- .matchBases(got, truth)
  cat(sprintf("\n  beta-binomial recovery: component correlation %s (phi truth %.0f, fitted %.0f)\n",
              paste(sprintf("%.3f", sort(m$correlation)), collapse = " "),
              s$phi, fit@dispersion))
  ## Measured 0.905 and 0.999 on this cohort. The band is below the
  ## weaker of the two rather than at it, because 200 clones over six days
  ## is a small cohort and the second component is the one carrying less
  ## of the signal.
  expect_gt(min(m$correlation), 0.85)
  ## And the concentration lands within a factor of a few of the truth.
  ## Not tighter: one global `phi` is being asked to describe counts whose
  ## depths are identical here but whose means span three orders.
  expect_gt(fit@dispersion / s$phi, 0.2)
  expect_lt(fit@dispersion / s$phi, 5)
})

test_that("the paths that assume a negative binomial refuse a beta-binomial fit", {
  ## Not graceful degradation. The conditional score and information, the
  ## quadrature and the held-out deviance are all written for the negative
  ## binomial, so running them on a beta-binomial fit would return a
  ## number computed from the wrong model, and a number is harder to
  ## notice than a refusal.
  tr <- .quiet(simulateTrajectories(n.group = 8L, n.clone = 30L, K = 2L,
                                    times = c(0, 14, 30, 60, 90, 180),
                                    theta = 20, ragged = FALSE, seed = 1L))
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         control = sternaControl(likelihood = "beta-binomial")))
  expect_error(cloneWeights(fit, intervals = TRUE), "not implemented")
  expect_error(cloneWeights(fit, intervals = TRUE), "beta-binomial")
  expect_error(assignClones(fit, method = "posterior"), "not implemented")
  expect_error(
    selectK(tr, n.basis = 1:2, lambda = 1, seed = 1L, nest.by = ".block",
            control = sternaControl(likelihood = "beta-binomial")),
    "not implemented")

  ## Everything that reads only the weights and the basis works, because
  ## those are the fit's own output whatever produced them.
  expect_s3_class(cloneWeights(fit, export.table = TRUE), "data.frame")
  expect_s3_class(basisCurves(fit, times = c(0, 90), export.table = TRUE),
                  "data.frame")
  expect_true(is.matrix(groupWeights(fit, group.by = ".block")))
  expect_s3_class(assignClones(fit, method = "dominant"), "data.frame")
})

test_that("why the negative binomial is the default, measured", {
  ## These numbers are the argument. They are asserted so that a future
  ## change of default has to confront them rather than reword them.

  ## 1. `phi` is not scale-free. The overdispersion factor relative to a
  ##    binomial is (n + phi) / (1 + phi), so one `phi` cannot serve
  ##    samples whose depths differ by two orders of magnitude. At
  ##    phi = 3e4 the factor is 1.1000, 1.9999 and 10.9996 at depths 3e3,
  ##    3e4 and 3e5, a tenfold range. `theta` is multiplicative in the
  ##    mean and so is the same assumption at every depth.
  fac <- function(n, phi) (n + phi) / (1 + phi)
  expect_equal(fac(c(3e3, 3e4, 3e5), 3e4),
               c(1.0999633, 1.9999333, 10.9996333), tolerance = 1e-6)
  ## The spread is the point: a single concentration cannot describe both
  ## ends of a cohort whose depths differ by a hundredfold.
  expect_gt(fac(3e5, 3e4) / fac(3e3, 3e4), 9)

  ## 2. `phi` therefore has to be of order `n` before the distribution is
  ##    even sane. At phi = 50, a 3e5-template sample and a true frequency
  ##    of 2e-4 has an expected count of 60 and puts 92 percent of its
  ##    mass on zero.
  p0 <- exp(.dbetabinomLog(0, log(2e-4), 3e5, 50, lchoose(3e5, 0)))
  expect_equal(p0, 0.9166, tolerance = 1e-3)
  ## The negative binomial at theta = 20 puts essentially none there.
  expect_lt(exp(.dnbinomLog(0, log(60), 20, lgamma(1))), 1e-6)

  ## 3. On the frequency scale the two disagree about which clones are
  ##    variable. The beta-binomial's coefficient of variation goes as
  ##    1/sqrt(mu * phi), so a rare clone is unboundedly more variable in
  ##    relative terms; the negative binomial's tends to 1/sqrt(theta).
  ##    Measured at depth 3e4: BB runs 0.081 to 8.165 as mu falls from
  ##    1e-2 to 1e-6 while NB runs 0.231 to 5.778, and the ratio moves
  ##    monotonically in favor of the negative binomial as the clone gets
  ##    rarer.
  n <- 3e4
  mus <- 10^-(2:6)
  cv.bb <- sqrt(mus * (1 - mus) * (n + 3e4) / (n * (1 + 3e4))) / mus
  cv.nb <- sqrt(mus / n + mus^2 / 20) / mus
  expect_equal(unname(cv.bb[c(1L, 5L)]), c(0.0816, 8.1650), tolerance = 1e-3)
  expect_equal(unname(cv.nb[c(1L, 5L)]), c(0.2309, 5.7783), tolerance = 1e-3)
  expect_true(all(diff(cv.bb / cv.nb) > 0))

  ## 4. And a correction to the claim this package used to make for
  ##    itself. Depth-awareness is NOT a negative binomial exclusive: the
  ##    beta-binomial also charges more for a zero in a deep sample than a
  ##    shallow one. It charges about half as much. So the honest
  ##    statement is that both carry depth and the negative binomial
  ##    carries it more steeply, not that only one does.
  nb.cost <- vapply(c(3e3, 3e5), function(nn) {
    -.dnbinomLog(0, log(nn * 2e-4), 20, lgamma(1))
  }, numeric(1L))
  bb.cost <- vapply(c(3e3, 3e5), function(nn) {
    -.dbetabinomLog(0, log(2e-4), nn, 3e4, lchoose(nn, 0))
  }, numeric(1L))
  expect_equal(nb.cost, c(0.59, 27.73), tolerance = 1e-2)
  expect_equal(bb.cost, c(0.57, 14.39), tolerance = 1e-2)
  expect_gt(nb.cost[2L] / bb.cost[2L], 1.5)
  ## Both rise steeply with depth, which is the property that matters.
  expect_gt(nb.cost[2L] / nb.cost[1L], 20)
  expect_gt(bb.cost[2L] / bb.cost[1L], 20)
})

test_that("the censored path runs through a beta-binomial fit", {
  ## `.pbetabinomLog()` is oracled against `VGAM` above, but that says
  ## nothing about its wiring: the `lchoose(n, j)` matrix is built for the
  ## censored rows only and indexed by `j + 1`, `cens.q` is a floor minus
  ## one, and all three have to line up with `dat$cens`. Oracling a
  ## function and never calling it through the objective leaves exactly
  ## that untested, so this fits with a floor set.
  skip_if_not_installed("VGAM")
  ## Deep samples, so that a floor of three censors the rare cells
  ## without emptying whole clones. At the default depth it leaves 39 of
  ## 180 clones with no positive count anywhere, which the engine
  ## correctly refuses to fit.
  tr <- .quiet(simulateTrajectories(n.group = 6L, n.clone = 30L, K = 2L,
                                    times = c(0, 14, 30, 60, 90, 180),
                                    theta = 20, ragged = FALSE, seed = 1L,
                                    depth = 3e5))
  ## A floor above one is what censors: a zero then means "below three"
  ## rather than "none seen". The data has to be consistent with the
  ## floor it declares, which is a contract `.sternaData()` enforces, so
  ## the counts below it are set to zero exactly as a real detection
  ## floor would have reported them.
  cnt <- SummarizedExperiment::assay(tr, "count")
  cnt[cnt > 0 & cnt < 3] <- 0
  SummarizedExperiment::assay(tr, "count") <- cnt
  SummarizedExperiment::colData(tr)$floor <- 3
  tr@floorVar <- "floor"
  ## Applying a floor can leave a clone with nothing positive anywhere,
  ## which the engine refuses and should: there is no amplitude to start
  ## from. A real pipeline drops those at `min.timepoints`, so this does
  ## the same rather than lowering the floor until the problem goes away.
  keep <- rowSums(as.matrix(SummarizedExperiment::assay(tr, "count"))) > 0
  tr <- tr[keep, ]
  spec <- .psplineSpec(range(as.numeric(
    SummarizedExperiment::colData(tr)[[tr@timeVar]])), 10L, 3L, 2L)
  dat <- .sternaData(tr, spec, 1)
  ## The fixture has to actually censor something, or this test is about
  ## nothing.
  expect_gt(length(dat$cens), 20L)
  expect_true(all(dat$cens.q == 2L))

  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                         control = sternaControl(likelihood = "beta-binomial")))
  expect_s4_class(fit, "SternaFit")
  ## The gradient, not the status code. `nlminb` reports status 1 here on
  ## aarch64-apple-darwin23 under R 4.6.2 and 0 on darwin20 under R 4.5.0,
  ## at the same optimum. A convergence flag is not evidence about this
  ## fit, and the test is about the censored path reaching a fit at all.
  cat(sprintf("\n  censored beta-binomial: status %d, gradient %.2e\n",
              fit@convergence$status, fit@convergence$gradient.norm))
  expect_lt(fit@convergence$gradient.norm, 1e-2)

  ## And the censoring changed the answer, which is the check that the
  ## branch was entered rather than skipped. Treating a censored zero as
  ## an observed zero is a different likelihood.
  tr2 <- tr
  tr2@floorVar <- NA_character_
  plain <- .hush(runSterna(tr2, n.basis = 2L, lambda = 1, seed = 1L,
                           control = sternaControl(likelihood = "beta-binomial")))
  expect_false(isTRUE(all.equal(fit@convergence$objective,
                                plain@convergence$objective)))
  cat(sprintf("\n  beta-binomial with a floor of 3: objective %.4f against %.4f uncensored, %d censored cells\n",
              fit@convergence$objective, plain@convergence$objective,
              length(dat$cens)))

  ## The same contrast under the negative binomial, so the comparison is
  ## about censoring and not about the beta-binomial.
  nb <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L))
  nb2 <- .hush(runSterna(tr2, n.basis = 2L, lambda = 1, seed = 1L))
  expect_false(isTRUE(all.equal(nb@convergence$objective,
                                nb2@convergence$objective)))
})

test_that("a fixed concentration is honored under the beta-binomial", {
  ## `dispersion` holds the parameter at a value instead of estimating it,
  ## and the slot it maps off is shared between the two likelihoods, so
  ## the mapping has to still work when the parameter means something
  ## else.
  tr <- .quiet(simulateTrajectories(n.group = 6L, n.clone = 25L, K = 2L,
                                    times = c(0, 14, 30, 60, 90, 180),
                                    theta = 20, ragged = FALSE, seed = 1L))
  for (ph in c(2e3, 5e4)) {
    fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                           control = sternaControl(likelihood = "beta-binomial",
                                                   dispersion = ph)))
    expect_equal(fit@dispersion, ph, info = format(ph))
    expect_identical(fit@convergence$status, 0L, info = format(ph))
  }
  ## Held, not merely started there: the two fixed fits above differ from
  ## each other and from a free fit, so the value is doing something.
  free <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                          control = sternaControl(likelihood = "beta-binomial")))
  expect_false(isTRUE(all.equal(free@dispersion, 5e4, tolerance = 1e-3)))
  expect_false(isTRUE(all.equal(free@dispersion, 2e3, tolerance = 1e-3)))
})

test_that("the logit link is what keeps the fit inside the domain", {
  ## The reason this path uses a logit link and the negative binomial a
  ## log one. A log link leaves the expected frequency unbounded; the
  ## density does have a barrier at one, but `nlminb` steps, and `lgamma`
  ## of a negative argument is NaN rather than +Inf, so there is no
  ## gradient to push back with. Measured: a free fit of 6 groups by 25
  ## clones died with "NA/NaN gradient evaluation" under the log link and
  ## converges under the logit one.
  ##
  ## So what is asserted is that the fit converges across cohorts and
  ## that no expected frequency ever reaches one.
  ##
  ## The linear predictor is recoverable from the stored fit without
  ## touching the engine, because canonicalization leaves the product
  ## alone: `s_can * sum_k beta_can_k b_can_k` equals
  ## `s_fit * sum_k p_k b_fit_k` exactly, the per-component peaks
  ## canceling against the amplitude factor they were moved into.
  for (cfg in list(c(6L, 25L), c(8L, 40L), c(10L, 30L), c(12L, 20L))) {
    tr <- .quiet(simulateTrajectories(n.group = cfg[1L], n.clone = cfg[2L],
                                      K = 2L,
                                      times = c(0, 14, 30, 60, 90, 180),
                                      theta = 20, ragged = FALSE, seed = 1L))
    fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                           control = sternaControl(likelihood = "beta-binomial")))
    lab <- sprintf("%d x %d", cfg[1L], cfg[2L])
    ## It converged at all, which under the log link it sometimes did not.
    expect_lt(fit@convergence$gradient.norm, 1e-2, label = lab)

    tsamp <- as.numeric(
      SummarizedExperiment::colData(fit@data)[[fit@data@timeVar]])
    b <- basisCurves(fit, times = tsamp)
    h <- fit@beta %*% t(b)
    lp <- log(as.vector(fit@scale)) + log(h)
    link <- lp - log(1 + exp(lp))
    expect_true(.betabinomDomain(link)$ok, label = lab)
    expect_lt(max(exp(link)), 1)
    ## And the link is doing something rather than being a no-op: the two
    ## differ by about the frequency itself.
    expect_gt(max(abs(exp(link) / exp(lp) - 1)), 1e-4)
  }
})

test_that("the objective really applies the logit link", {
  ## This replaces a guard that could not fire. The old one asked
  ## `.betabinomDomain(lp - log(1 + exp(lp)))` whether a sigmoid returns
  ## something below one, which it always does, so it reported `ok` for
  ## every input and deleting it changed nothing.
  ##
  ## The link is a property of the objective, so this evaluates the
  ## objective. `.sternaNll()` at a fixed parameter set, against a
  ## beta-binomial log-likelihood written out with `VGAM` at
  ## `p = m / (1 + m)`. Remove the link from the engine and the two
  ## disagree deterministically, on every cohort, instead of the removal
  ## showing up as an intermittent NaN gradient on some cohorts only.
  skip_if_not_installed("VGAM")
  tr <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 20L, K = 2L,
                                    times = c(0, 30, 90, 180), seed = 1L,
                                    ragged = FALSE))
  spec <- .psplineSpec(range(as.numeric(
    SummarizedExperiment::colData(tr)[[tr@timeVar]])), 10L, 3L, 2L)
  dat <- .sternaData(tr, spec, 0.5)
  ctl <- sternaControl(likelihood = "beta-binomial")
  p <- .sternaInit(dat, 2L, ctl, "beta-binomial")
  got <- .sternaNll(dat, 2L, "beta-binomial")(p)

  ## The same number, written out. `m` is the product of the stored
  ## parameterization and `p = m / (1 + m)` is the link.
  m <- exp(.sternaLogMu(dat, p, 2L) - dat$log.depth)
  phi <- exp(p$log.theta)
  prob <- m / (1 + m)
  ll <- sum(VGAM::dbetabinom.ab(dat$count, size = dat$depth,
                                shape1 = prob * phi,
                                shape2 = (1 - prob) * phi, log = TRUE))
  pri <- sum(stats::dnorm(p$log.s, p$s.mu, exp(p$log.s.sd), log = TRUE)) +
    sum(stats::dnorm(p$eta[, 1L], p$eta.mu[1L], exp(p$log.eta.sd),
                     log = TRUE))
  DL <- p$log.gamma %*% t(dat$D)
  want <- -ll - pri + dat$lambda * sum(DL * DL)
  expect_equal(as.numeric(got), want, tolerance = 1e-8)

  ## And the log link gives a different number, so the comparison has
  ## content: this is what the engine would score without the link.
  ll.log <- sum(VGAM::dbetabinom.ab(dat$count, size = dat$depth,
                                    shape1 = m * phi,
                                    shape2 = (1 - m) * phi, log = TRUE))
  expect_false(isTRUE(all.equal(-ll.log - pri + dat$lambda * sum(DL * DL),
                                as.numeric(got), tolerance = 1e-6)))
})

test_that("what the plots draw is a frequency, not its odds", {
  ## `.fittedMean()` exists because three callers multiplied `scale` by
  ## the weights and called the product a frequency. On this path that
  ## product is the ODDS, so on a cohort with dominant clones the drawn
  ## line left the unit interval entirely: measured 181 of 5000 values
  ## above one under an axis labeled "Frequency", peaking at 1.783 where
  ## the fitted frequency was 0.641 and the observed points reached 0.668.
  skip_if_not_installed("VGAM")
  ## Dominant clones on purpose, because at 1e-4 frequencies the odds and
  ## the frequency agree to four figures and nothing shows.
  s <- .ciSim(6L, 25L, 2L, c(0, 30, 90, 180), seed = 21L,
              likelihood = "beta-binomial", s.mu = -2, s.sd = 0.2)
  fit <- .hush(runSterna(s$tr, n.basis = 2L, lambda = 1, seed = 5L,
                         control = sternaControl(likelihood = "beta-binomial")))
  grid <- seq(0, 180, length.out = 50L)
  b <- basisCurves(fit, times = grid)
  odds <- (as.vector(fit@scale) * fit@beta) %*% t(b)
  freq <- .fittedMean(fit, b)

  ## The fixture has to be able to tell them apart, or this is vacuous.
  expect_gt(max(odds), 1)
  ## And what is drawn cannot leave the interval a frequency lives in.
  expect_true(all(freq > 0 & freq < 1))
  expect_equal(as.vector(freq), as.vector(odds / (1 + odds)))

  ## Through the exported surface, which is what a reader sees.
  tab <- .hush(plotTrajectory(fit, clones = rownames(fit@beta)[1:3],
                              export.table = TRUE))
  fv <- tab$value[!is.na(tab$value)]
  expect_true(all(fv >= 0 & fv <= 1))
  flow <- .hush(plotCloneFlow(fit, export.table = TRUE))
  expect_true(all(flow$value >= 0 & flow$value <= 1))

  ## A negative binomial fit is untouched by any of this: there the
  ## product IS the frequency.
  nb <- .hush(runSterna(s$tr, n.basis = 2L, lambda = 1, seed = 5L))
  bn <- basisCurves(nb, times = grid)
  expect_equal(.fittedMean(nb, bn),
               (as.vector(nb@scale) * nb@beta) %*% t(bn))
})

test_that("per-sample depth reaches the beta-binomial likelihood", {
  ## Every beta-binomial fixture had one constant depth, so the
  ## likelihood could have ignored depth per sample entirely and the
  ## suite would have stayed green. Depth is the axis the whole argument
  ## for the default rests on, so it gets a cohort that varies it by a
  ## hundredfold and a comparison that can only differ if the depth is
  ## read per sample.
  tr <- .quiet(simulateTrajectories(n.group = 6L, n.clone = 25L, K = 2L,
                                    times = c(0, 14, 30, 60, 90, 180),
                                    theta = 20, ragged = FALSE, seed = 1L,
                                    depth = c(3e3, 3e5)))
  ## A beta-binomial draws a count out of a number of draws, so the
  ## depths have to be whole. `simulateTrajectories()` samples a
  ## continuous range.
  cd0 <- SummarizedExperiment::colData(tr)
  cd0[[tr@depthVar]] <- round(cd0[[tr@depthVar]])
  SummarizedExperiment::colData(tr) <- cd0
  d <- as.numeric(SummarizedExperiment::colData(tr)[[tr@depthVar]])
  expect_gt(max(d) / min(d), 50)

  ## The same counts with every depth replaced by one number. If the
  ## likelihood used a cohort-level depth, these two would agree.
  flat <- tr
  cd <- SummarizedExperiment::colData(flat)
  cd[[flat@depthVar]] <- rep(round(stats::median(d)), ncol(flat))
  SummarizedExperiment::colData(flat) <- cd

  a <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                       control = sternaControl(likelihood = "beta-binomial")))
  bb <- .hush(runSterna(flat, n.basis = 2L, lambda = 1, seed = 1L,
                        control = sternaControl(likelihood = "beta-binomial")))
  expect_false(isTRUE(all.equal(a@convergence$objective,
                               bb@convergence$objective)))
  expect_false(isTRUE(all.equal(a@dispersion, bb@dispersion,
                                tolerance = 1e-3)))
  cat(sprintf("\n  depth %0.0f to %0.0f: phi %.0f against %.0f on flattened depths\n",
              min(d), max(d), a@dispersion, bb@dispersion))
})

test_that("a masked term cannot poison another observation's tail", {
  ## `acc + keep * exp(lj - l0)` evaluated every term for every row and
  ## only then masked, so a term that overflowed at a masked-out `j` gave
  ## `0 * Inf`, which is NaN, and the NaN landed on a row whose own tail
  ## was finite. One sample with a high floor corrupted another sample's
  ## answer. The mask is inside the exponent now.
  ##
  ## Two very different floors in one call, at the dispersion ceiling
  ## the default bounds allow. The large floor is inside what the
  ## censored tail can integrate; beyond that `.sternaData()` refuses at
  ## setup, because an overflowing term makes the tail `+Inf` and so an
  ## objective the optimizer runs toward.
  got <- .pnbinomLog(c(1L, 30L), c(14, 14), 1e6)
  expect_true(all(is.finite(got)))
  ## The floor-1 row's answer must equal what it gets on its own, which
  ## is what the masking bug broke.
  expect_equal(got[1L], .pnbinomLog(1L, 14, 1e6), tolerance = 1e-10)
  expect_equal(got[1L], stats::pnbinom(1L, size = 1e6, mu = exp(14),
                                       log.p = TRUE), tolerance = 1e-8)
  expect_equal(got[2L], stats::pnbinom(30L, size = 1e6, mu = exp(14),
                                       log.p = TRUE), tolerance = 1e-8)

  ## And the same shape on the beta-binomial side.
  n <- c(3e5, 3e5)
  q <- c(1L, 30L)
  lcj <- outer(n, 0:max(q), lchoose)
  bbgot <- .pbetabinomLog(q, log(c(0.2, 0.2)), n, 1e4, lcj)
  expect_true(all(is.finite(bbgot)))
  expect_equal(bbgot[1L],
               .pbetabinomLog(1L, log(0.2), 3e5, 1e4,
                              matrix(lchoose(3e5, 0:1), 1L, 2L)),
               tolerance = 1e-10)
})

test_that("a detection floor too large to integrate is refused at setup", {
  ## The other half of the masked-term problem. Masking inside the
  ## exponent stops a masked term poisoning another row, but a term that
  ## overflows at an UNMASKED `j` makes the tail `+Inf`, hence the
  ## negative log-likelihood `-Inf`, hence an objective the optimizer
  ## runs toward. That is worse than a NaN, so the combination is refused
  ## before any fitting starts.
  tr <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 10L, K = 2L,
                                    times = c(0, 30, 90, 180), seed = 1L,
                                    ragged = FALSE, depth = 3e5))
  spec <- .psplineSpec(c(0, 180), 10L, 3L, 2L)
  withFloor <- function(f) {
    z <- tr
    cnt <- SummarizedExperiment::assay(z, "count")
    cnt[cnt > 0 & cnt < f] <- 0
    SummarizedExperiment::assay(z, "count") <- cnt
    SummarizedExperiment::colData(z)$floor <- f
    z@floorVar <- "floor"
    z
  }
  ## Inside the bound: `q log(n) - lgamma(q+1)` at a floor of 31 and a
  ## depth of 3e5 is well under 650.
  expect_no_error(.sternaData(withFloor(31), spec, 1))
  ## Outside it. The refusal names the floor, the depth and the bound.
  e <- expect_error(.sternaData(withFloor(200), spec, 1),
                    "too large to integrate")
  expect_match(conditionMessage(e), "709")
  expect_match(conditionMessage(e), "lgamma")

  ## And it is the product of floor and depth that matters, not the floor
  ## alone: the same floor at a shallow depth is fine, because the bound
  ## grows with log(n).
  shallow <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 10L,
                                         K = 2L, times = c(0, 30, 90, 180),
                                         seed = 1L, ragged = FALSE,
                                         depth = 200))
  cnt <- SummarizedExperiment::assay(shallow, "count")
  cnt[cnt > 0 & cnt < 60] <- 0
  SummarizedExperiment::assay(shallow, "count") <- cnt
  SummarizedExperiment::colData(shallow)$floor <- 60
  shallow@floorVar <- "floor"
  expect_lt(59 * log(200) - lgamma(60), 650)
  expect_gt(199 * log(3e5) - lgamma(200), 650)
})
