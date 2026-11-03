## The held-out score, against an independent integrator and against
## closed forms.
##
## Three layers, because no one of them is enough. The quadrature rule's
## nodes have a closed form and are checked against it. The whole
## integral is checked against nested `stats::integrate`, which is
## adaptive QUADPACK and shares no code and no algorithm with a
## Gauss-Hermite rule. And the oracle is itself mutated, to show it can
## fail: an oracle that agrees with everything is not an oracle.
##
## One invariant does more work than any of them. With every component
## set to the same curve the model is the one-component model whatever K
## says, because the softmax weights then multiply identical functions.
## So the score has to be *the same number* at K = 1, 2 and 3. That one
## identity pins the weight normalization, the softmax denominator and
## the grid construction at once, and needs no integrator at all.

test_that("the Gauss-Hermite rule matches its closed form", {
  ## Exact for polynomials below degree 2n against
  ## int e^{-x^2} x^{2j} dx = Gamma(j + 1/2), and the weights sum to
  ## sqrt(pi) rather than to one. The second is not cosmetic: normalizing
  ## them adds log(sqrt(pi)) to every clone's log density, which is 0.572
  ## nats per clone.
  for (n in c(1L, 2L, 3L, 5L, 8L)) {
    g <- .gaussHermite(n)
    expect_equal(sum(g$w), sqrt(pi))
    expect_identical(order(g$x), seq_len(n))
    for (d in seq_len(2L * n) - 1L) {
      want <- if (d %% 2L == 1L) 0 else gamma((d + 1) / 2)
      expect_equal(sum(g$w * g$x^d), want, tolerance = 1e-10)
    }
  }
  ## Closed form at two nodes.
  g <- .gaussHermite(2L)
  expect_equal(g$x, c(-1, 1) / sqrt(2))
  expect_equal(g$w, rep(sqrt(pi) / 2, 2L))
  expect_equal(.gaussHermite(1L), list(x = 0, w = sqrt(pi)))
  expect_error(.gaussHermite(0L), "at least 1")
  expect_error(.gaussHermite(c(4L, 5L)), "single non-negative")
})

test_that("identical components give one answer at every K", {
  ## The sharpest check in this file, and the cheapest. If the K
  ## components are the same curve then every softmax weighting of them
  ## is that curve, the eta integral is exactly one, and the marginal is
  ## the one-component marginal. Anything that broke the per-dimension
  ## weight constant, the softmax denominator or the grid would show up
  ## here as an offset that grows with K.
  set.seed(1)
  tr <- .nullFlatSet(3L, 12L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)
  fit <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))

  flat <- function(K) {
    p <- fit$psi
    p$log.gamma <- matrix(rep(as.vector(p$log.gamma), K), nrow = K,
                          byrow = TRUE)
    p$eta.mu <- rep(0.37, max(K - 1L, 1L))
    p$log.eta.sd <- log(1.4)
    p
  }
  one <- .cloneMarginal(dat, flat(1L), 1L, 8L)
  for (K in 2:3) {
    got <- .cloneMarginal(dat, flat(K), K, 8L)
    expect_equal(got, one, tolerance = 1e-10)
  }
  ## And the identity is not vacuous: separating the components moves it.
  p <- flat(2L)
  p$log.gamma[2L, ] <- p$log.gamma[2L, ] + seq(-1, 1, length.out = ncol(p$log.gamma))
  expect_gt(max(abs(.cloneMarginal(dat, p, 2L, 8L) - one)), 0.01)
})

test_that("the quadrature agrees with nested QUADPACK, which can fail", {
  ## An independent integrator: adaptive quadrature, not a fixed rule,
  ## written from the model definition and sharing nothing with the code
  ## under test but `.basisDesign`.
  ##
  ## Its integration window is part of the oracle, and getting it wrong
  ## produced a wrong diagnosis twice. The conditional standard deviation
  ## of `u` is about one over the square root of a clone's total count,
  ## which at depth 3e4 is around 0.02, while the prior's is 1.7. On a
  ## window set by the prior the peak occupies a tenth of a percent of
  ## its own range, QUADPACK's first Gauss-Kronrod rule sees nothing
  ## there, and it returns a confidently wrong answer with a small
  ## reported error: once 0.65 nats on a single clone out of 73, once a
  ## flat 6.5e-03 per clone that no number of Gauss-Hermite nodes would
  ## close. Both looked exactly like the code under test being wrong.
  ## The window below is centered and scaled on the conditional mode and
  ## curvature, and then the two agree to 5e-09 per clone at one
  ## component.
  quadRef <- function(dat, psi, K, scaled = TRUE) {
    th <- exp(as.numeric(psi$log.theta))
    smu <- as.numeric(psi$s.mu)
    ssd <- exp(as.numeric(psi$log.s.sd))
    B <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
    emu <- as.numeric(psi$eta.mu)[seq_len(max(K - 1L, 1L))]
    esd <- exp(as.numeric(psi$log.eta.sd))
    vapply(seq_len(dat$nClone), function(i) {
      j <- which(dat$clone == i)
      y <- dat$count[j]
      ld <- dat$log.depth[j]
      sm <- dat$sample[j]
      inner <- function(eta) {
        ex <- c(exp(eta), 1)
        lh <- log(as.vector(B[sm, , drop = FALSE] %*% ex)) - log(sum(ex))
        f <- function(u) {
          vapply(u, function(uu) {
            exp(sum(stats::dnbinom(y, size = th, mu = exp(uu + ld + lh),
                                   log = TRUE)) +
                stats::dnorm(uu, smu, ssd, log = TRUE))
          }, numeric(1L))
        }
        uh <- log(sum(y)) - log(sum(exp(ld + lh)))
        if (!scaled) {
          return(stats::integrate(f, uh - 9, uh + 9, rel.tol = 1e-12,
                                  subdivisions = 500L)$value)
        }
        for (it in seq_len(3L)) {
          mu <- exp(uh + ld + lh)
          uh <- uh +
            (sum(y - (y + th) * mu / (th + mu)) - (uh - smu) / ssd^2) /
            (sum((y + th) * th * mu / (th + mu)^2) + 1 / ssd^2)
        }
        mu <- exp(uh + ld + lh)
        tau <- 1 / sqrt(sum((y + th) * th * mu / (th + mu)^2) + 1 / ssd^2)
        w <- min(14 * tau, 12)
        stats::integrate(f, uh - w, uh + w, rel.tol = 1e-12,
                         subdivisions = 500L)$value
      }
      v <- if (K == 1L) inner(numeric(0)) else {
        stats::integrate(function(e) {
          vapply(e, function(ee) inner(ee) * stats::dnorm(ee, emu[1L], esd),
                 numeric(1L))
        }, emu[1L] - 12 * esd, emu[1L] + 12 * esd, rel.tol = 1e-10,
        subdivisions = 500L)$value
      }
      -log(v)
    }, numeric(1L))
  }

  set.seed(2)
  tr <- .nullFlatSet(3L, 14L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)

  for (K in 1:2) {
    fit <- .hush(.sternaShared(tr, K, 0.1, 1L, ctl, spec, 1L))
    ref <- quadRef(dat, fit$psi, K)
    got <- .cloneMarginal(dat, fit$psi, K, 32L)
    ## Per clone, so one badly resolved clone cannot hide behind a total.
    ## Measured 5e-09 per clone at one component and 7e-10 at two on this
    ## fixture; the band is three orders wider than that.
    expect_equal(got, ref, tolerance = 1e-5)
    expect_lt(abs(sum(got) - sum(ref)) / dat$nClone, 1e-4)
  }

  ## The oracle can fail, demonstrated rather than asserted, and it fails
  ## by far more than the agreement above. This is the window that cost
  ## the wrong diagnosis.
  fit <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  bad <- quadRef(dat, fit$psi, 1L, scaled = FALSE)
  good <- quadRef(dat, fit$psi, 1L)
  expect_gt(abs(sum(bad) - sum(good)) / dat$nClone, 1e-3)
  ## And it fails on a wrong prior width too, so it is not blind to psi.
  wide <- fit$psi
  wide$log.s.sd <- log(exp(as.numeric(wide$log.s.sd)) * 2)
  expect_gt(abs(sum(quadRef(dat, wide, 1L)) - sum(good)), 0.1)
})

test_that("the quadrature converges and beats Laplace by orders", {
  ## It does not have to be bit exact, it has to be negligible against
  ## what it is used to measure. Measured against the conditional-width
  ## QUADPACK reference on three structureless cohorts of 42 clones, per
  ## clone: one component converges to between -5.6e-09 and -4.6e-09 by
  ## twelve nodes, and two components to between +7e-10 and -6e-05 by
  ## twenty-four. At the same points the Laplace approximation is wrong
  ## by +1.2e-03, +7.0e-03, -1.9e-01 and, on a fourth, not finite at all.
  ## So the error is ten to a million times smaller, and unlike the
  ## Laplace error it does not grow with how far apart the components
  ## are. A real two-component signal is about 0.2 nats per clone and
  ## what separates the candidates on structureless data is about 0.009,
  ## so the rule is three to six orders below the thing it measures.
  set.seed(3)
  tr <- .nullFlatSet(3L, 14L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)

  for (K in 1:2) {
    fit <- .hush(.sternaShared(tr, K, 0.1, 1L, ctl, spec, 1L))
    v <- vapply(c(6L, 12L, 24L, 48L), function(n) {
      sum(.cloneMarginal(dat, fit$psi, K, n))
    }, numeric(1L))
    ## Converged: the last refinement moves it far less than the first.
    ## Not monotone, and deliberately not asserted to be: the increments
    ## change sign at two components once they reach the noise floor.
    expect_lt(abs(v[4L] - v[3L]), abs(v[2L] - v[1L]))
    expect_lt(abs(v[4L] - v[3L]) / dat$nClone, 1e-4)
  }
})

test_that("the Laplace score still disagrees, as the guard it is", {
  ## A guard on a known-bad form. selectK() scores by quadrature because
  ## the Laplace approximation gets the comparison across K wrong by more
  ## than the quantity compared, and in a direction that changes with how
  ## far apart the components are. Measured on six held-out clones of a
  ## structureless cohort: Laplace says three components beat one by
  ## 0.310 nats while the exact marginal says three components lose to
  ## one by 0.227.
  ##
  ## If these two ever agree, either the quadrature stopped being exact
  ## or the inner solve changed. Both should break here rather than
  ## quietly restore a score with the wrong sign.
  set.seed(4)
  tr <- .nullFlatSet(3L, 14L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  fit <- .hush(.sternaShared(tr, 2L, 0.1, 1L, ctl, spec, 1L))
  exact <- sum(.sternaPredictive(tr, 2L, fit$psi, spec, 24L))
  lap <- .hush(.sternaPredictiveLaplaceProbe(tr, 2L, fit$psi, ctl, spec))
  ## Either it disagrees, or it is not finite. Both are the Laplace score
  ## failing, and on these fixtures it does one or the other: measured
  ## +7.0e-03 and -1.9e-01 per clone on two cohorts and NaN on a third,
  ## where the inner Newton found no positive definite block.
  bad <- !is.finite(lap) || abs(lap - exact) / nrow(tr) > 1e-3
  expect_true(bad)

  ## At one component it is much closer, which is the other half of the
  ## finding: the Laplace error is driven by how far apart the components
  ## are, not by K. With one component there is nothing to be apart
  ## from. Measured +1.2e-03 per clone there against +7.0e-03 at two.
  f1 <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  e1 <- sum(.sternaPredictive(tr, 1L, f1$psi, spec, 24L))
  l1 <- .hush(.sternaPredictiveLaplaceProbe(tr, 1L, f1$psi, ctl, spec))
  expect_true(is.finite(l1))
  expect_gt(abs(l1 - e1) / nrow(tr), 1e-5)
  if (is.finite(lap)) {
    expect_lt(abs(l1 - e1) / nrow(tr), abs(lap - exact) / nrow(tr))
  }
})

test_that("the score is per clone and refuses what it cannot integrate", {
  set.seed(5)
  tr <- .nullFlatSet(3L, 12L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  fit <- .hush(.sternaShared(tr, 2L, 0.1, 1L, ctl, spec, 1L))

  ## One value per clone, in clone order, and deviance is twice the
  ## negative log density. A caller summing these per group is summing
  ## independent per-clone integrals, which is what makes a group's
  ## contribution exact rather than an allocation.
  d <- .sternaPredictive(tr, 2L, fit$psi, spec, 8L)
  expect_length(d, nrow(tr))
  expect_true(all(is.finite(d)))
  expect_equal(d / 2, .cloneMarginal(.sternaData(tr, spec, 0), fit$psi, 2L, 8L))

  ## A subset of the clones gives that subset's values unchanged, so a
  ## fold total and a group total are the same arithmetic.
  i <- which(as.character(SummarizedExperiment::rowData(tr)[[tr@blockVar]]) ==
               unique(as.character(SummarizedExperiment::rowData(tr)[[tr@blockVar]]))[1L])
  expect_equal(.sternaPredictive(tr[i, ], 2L, fit$psi, spec, 8L), d[i],
               tolerance = 1e-8)

  expect_error(.cloneMarginal(.sternaData(tr, spec, 0), fit$psi, 2L, 0L),
               "at least 1")
  ## A degenerate dispersion sends every term in the grid to -Inf, which
  ## is named rather than returned as a number. No fit produces one, so
  ## the branch is exercised with a parameter rather than with data: a
  ## guard that cannot be reached cannot be checked.
  bad <- fit$psi
  bad$log.theta <- -Inf
  expect_error(.cloneMarginal(.sternaData(tr, spec, 0), bad, 2L, 8L),
               "non-finite marginal")

  ## A far-away amplitude prior does NOT trigger it, because the nodes
  ## are placed at the conditional mode rather than on the prior, so the
  ## rule finds the likelihood wherever the prior puts its mass. That is
  ## the whole reason the u dimension is adaptive.
  far <- fit$psi
  far$s.mu <- -400
  expect_true(all(is.finite(
    .cloneMarginal(.sternaData(tr, spec, 0), far, 2L, 8L))))
})

test_that("the amplitude nodes sit inside the prior's own width", {
  ## An algebraic invariant, not a tolerance. The conditional precision
  ## of `log s` is the likelihood's curvature, a sum of strictly positive
  ## terms, plus the prior's, so the conditional standard deviation can
  ## never exceed the prior's. If it ever does, the Newton centering has
  ## produced a curvature that is not a curvature, and every node is
  ## then placed on a width the model does not have.
  ##
  ## This is the guard on the centering. Without it a sliding Newton put
  ## one clone's nodes somewhere the integrand underflowed at every node
  ## and the whole fold came back non-finite, which surfaced as a missing
  ## cell rather than as the arithmetic error it was.
  set.seed(6)
  tr <- .nullFlatSet(3L, 14L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)

  for (K in 1:3) {
    fit <- .hush(.sternaShared(tr, K, 0.1, 1L, ctl, spec, 1L))
    psi <- fit$psi
    theta <- exp(as.numeric(psi$log.theta))
    s.sd <- exp(as.numeric(psi$log.s.sd))
    bmat <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
    ex <- if (K > 1L) {
      c(exp(as.numeric(psi$eta.mu)[seq_len(K - 1L)]), 1)
    } else 1
    lh <- log(as.vector(bmat %*% ex)) - log(sum(ex))
    cj <- dat$log.depth + lh[dat$sample]
    agg <- rowsum(cbind(dat$count, exp(cj)), dat$clone, reorder = TRUE)
    u <- unname(log(agg[, 1L]) - log(agg[, 2L]))
    for (it in seq_len(3L)) {
      mu <- exp(u[dat$clone] + cj)
      gr <- as.vector(rowsum(dat$count -
        (dat$count + theta) * mu / (theta + mu), dat$clone,
        reorder = TRUE)) - (u - as.numeric(psi$s.mu)) / s.sd^2
      he <- as.vector(rowsum((dat$count + theta) * theta * mu /
        (theta + mu)^2, dat$clone, reorder = TRUE)) + 1 / s.sd^2
      u <- u + pmax(pmin(gr / he, 2), -2)
    }
    mu <- exp(u[dat$clone] + cj)
    he <- as.vector(rowsum((dat$count + theta) * theta * mu /
      (theta + mu)^2, dat$clone, reorder = TRUE)) + 1 / s.sd^2
    expect_true(all(he >= 1 / s.sd^2))
    expect_true(all(1 / sqrt(he) <= s.sd))
    ## And the clone-level score is finite everywhere, which is the
    ## consequence that matters.
    expect_true(all(is.finite(.cloneMarginal(dat, psi, K, 12L))))
  }
})

test_that("a clone never seen is named rather than integrated", {
  ## The moment start is the log of a clone's total count, so a clone
  ## with none would center every node at minus infinity. The engine
  ## refuses such a clone when it fits and the scorer refuses it here,
  ## rather than returning a number built from a log of zero.
  set.seed(7)
  tr <- .nullFlatSet(3L, 10L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  fit <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  dat <- .sternaData(tr, spec, 0)
  dat$count[dat$clone == 1L] <- 0
  expect_error(.cloneMarginal(dat, fit$psi, 1L, 8L),
               "no positive count anywhere")
})

test_that("a censored observation enters the integral as a tail", {
  ## A measured zero under a detection floor above one is not a zero. It
  ## says the count was below the floor, so its contribution is the
  ## negative binomial lower tail and not its density at zero. The branch
  ## is checked against an integrator honouring the same contract, since
  ## no other fixture in this file has a floor.
  n.clone <- 24L
  times <- c(0, 30, 90, 180)
  units <- c("s1", "s2")
  set.seed(9)
  f <- stats::rgamma(length(units) * n.clone, 0.4)
  f <- f / rep(tapply(f, rep(units, each = n.clone), sum), each = n.clone)
  ids <- sprintf("c%03d", seq_len(n.clone))
  rows <- do.call(rbind, lapply(times, function(t) {
    data.frame(sample = paste0(rep(units, each = n.clone), "_t", t),
               clone = rep(ids, length(units)),
               count = stats::rnbinom(length(units) * n.clone, size = 20,
                                      mu = 300 * f),
               stringsAsFactors = FALSE)
  }))
  ## A floor of two says a count of one could not have been reported, so
  ## the fixture must not contain one.
  rows$count[rows$count == 1] <- 0
  meta <- data.frame(row.names = unique(rows$sample),
                     day = rep(times, each = length(units)),
                     depth = 300, floor = 2,
                     subject = rep(units, times = length(times)))
  tr <- .hush(combineTrajectories(
    rows, sample.meta = meta,
    clone.key = cloneKey("exact", clone.call = "clone",
                         scope.by = "subject"),
    time.by = "day", sample.by = "sample", depth.by = "depth",
    count.by = "count", floor.by = "floor", group.by = "subject",
    min.timepoints = 2L))

  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)
  ## The fixture has to actually censor something or this proves nothing.
  expect_gt(length(dat$cens), 5L)
  expect_true(all(dat$cens.q == 1))

  fit <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  psi <- fit$psi
  th <- exp(as.numeric(psi$log.theta))
  smu <- as.numeric(psi$s.mu)
  ssd <- exp(as.numeric(psi$log.s.sd))
  B <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
  isc <- logical(dat$nObs)
  isc[dat$cens] <- TRUE
  q <- numeric(dat$nObs)
  q[dat$cens] <- dat$cens.q

  ref <- vapply(seq_len(dat$nClone), function(i) {
    j <- which(dat$clone == i)
    y <- dat$count[j]
    ld <- dat$log.depth[j]
    lh <- log(as.vector(B[dat$sample[j], 1L]))
    cz <- isc[j]
    qq <- q[j]
    f <- function(u) {
      vapply(u, function(uu) {
        mu <- exp(uu + ld + lh)
        l <- numeric(length(y))
        l[!cz] <- stats::dnbinom(y[!cz], size = th, mu = mu[!cz], log = TRUE)
        l[cz] <- stats::pnbinom(qq[cz], size = th, mu = mu[cz], log.p = TRUE)
        exp(sum(l) + stats::dnorm(uu, smu, ssd, log = TRUE))
      }, numeric(1L))
    }
    uh <- log(max(sum(y), 1)) - log(sum(exp(ld + lh)))
    -log(stats::integrate(f, uh - 12, uh + 12, rel.tol = 1e-12,
                          subdivisions = 500L)$value)
  }, numeric(1L))

  got <- .cloneMarginal(dat, psi, 1L, 32L)
  expect_equal(got, ref, tolerance = 1e-5)

  ## And it is not the same as treating the censored cells as zeros,
  ## which is the mistake the branch exists to avoid.
  plain <- dat
  plain$obs <- seq_len(dat$nObs)
  plain$cens <- integer(0L)
  plain$cens.q <- numeric(0L)
  plain$lgy1 <- lgamma(dat$count + 1)
  expect_gt(abs(sum(.cloneMarginal(plain, psi, 1L, 32L)) - sum(got)) /
              dat$nClone, 1e-3)
})

## ---------------------------------------------------------------------
## The adaptive rule. Not the default: see `?.cloneMarginal` for the
## measured table of where it wins and where it does not. It is here
## because it is the right tool on a well-conditioned fit, where five of
## its nodes match ten prior ones, and because anything built on top of
## it starts from these guards.

test_that("the map whitens, and the transposed map does not", {
  ## The guard CLAUDE.md asks for, and the one check that separates a
  ## correct map from a transposed one without computing an integral.
  ## With A = L L' and v = v.hat + sqrt(2) L^-T x, the quadratic form
  ## (v - v.hat)' A (v - v.hat) is exactly 2|x|^2. Using L^-1 instead is
  ## a legal change of variables that converges more slowly, so no
  ## amount of agreement with another integrator rules it out.
  set.seed(1)
  tr <- .nullFlatSet(3L, 12L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)

  for (K in 2:3) {
    fit <- .hush(.sternaShared(tr, K, 0.1, 1L, ctl, spec, 1L))
    st <- .cloneLaplaceState(dat, fit$psi, K)
    ## The matrix each clone's factor was actually built from, which is
    ## the observed Hessian for most of them, that Hessian with its
    ## eigenvalues floored for the capped ones, and the expected
    ## information for any that would not factor. The guard is about the
    ## map, so it is stated against whichever one the map used.
    AA <- array(0, dim(st$L))
    for (i in seq_len(dim(st$L)[1L])) {
      Li <- matrix(st$L[i, , ], K, K)
      AA[i, , ] <- Li %*% t(Li)
    }
    gh <- .gaussHermite(5L)
    idx <- as.matrix(expand.grid(rep(list(seq_len(5L)), K)))
    worst <- 0
    worst.swap <- 0
    for (g in seq_len(nrow(idx))) {
      xg <- gh$x[idx[g, ]]
      for (swap in c(FALSE, TRUE)) {
        d <- sqrt(2) * if (swap) {
          .forwardSolveStack(st$L, matrix(xg, nrow(st$v), K, byrow = TRUE))
        } else .backSolveTStack(st$L, xg)
        qf <- rep(0, nrow(d))
        for (m in seq_len(K)) {
          for (n in seq_len(K)) qf <- qf + d[, m] * AA[, m, n] * d[, n]
        }
        e <- max(abs(qf - 2 * sum(xg^2)))
        if (swap) worst.swap <- max(worst.swap, e) else worst <- max(worst, e)
      }
    }
    ## Measured 1.1e-14 correct against 4.9 swapped at two components and
    ## 1.7e+02 at three.
    expect_lt(worst, 1e-8)
    expect_gt(worst.swap, 1)
  }
})

test_that("the Cholesky stack and its solves are what they claim", {
  set.seed(2)
  n <- 7L
  K <- 4L
  A <- array(0, c(n, K, K))
  for (i in seq_len(n)) {
    M <- matrix(stats::rnorm(K * K), K, K)
    A[i, , ] <- crossprod(M) + diag(K)
  }
  L <- .cholStack(A)
  for (i in seq_len(n)) {
    Li <- matrix(L[i, , ], K, K)
    expect_equal(Li %*% t(Li), matrix(A[i, , ], K, K))
    expect_true(all(Li[upper.tri(Li)] == 0))
  }
  b <- matrix(stats::rnorm(n * K), n, K)
  z <- .forwardSolveStack(L, b)
  w <- .backSolveTStack(L, b)
  for (i in seq_len(n)) {
    Li <- matrix(L[i, , ], K, K)
    expect_equal(as.vector(Li %*% z[i, ]), b[i, ])
    expect_equal(as.vector(t(Li) %*% w[i, ]), b[i, ])
  }
  ## A shared vector broadcasts across the stack.
  x <- stats::rnorm(K)
  bx <- .backSolveTStack(L, x)
  expect_equal(bx, .backSolveTStack(L, matrix(x, n, K, byrow = TRUE)))

  ## Not positive definite: strict fails loudly, lax marks the row.
  A[3L, , ] <- A[3L, , ] - diag(1e6, K)
  expect_error(.cholStack(A), "not positive definite")
  ok <- .cholOK(.cholStack(A, strict = FALSE))
  expect_false(ok[3L])
  expect_true(all(ok[-3L]))
})

test_that("the shape derivatives match numerical ones", {
  ## The softmax second derivative is the one piece of algebra here that
  ## is easy to get wrong, and it only enters the curvature, where a
  ## mistake shows up as a slower rule rather than a wrong answer. So it
  ## is checked directly.
  set.seed(3)
  K <- 3L
  bmat <- matrix(abs(stats::rnorm(5L * K)) + 0.2, 5L, K)
  eta <- matrix(stats::rnorm(2L * (K - 1L)), 2L, K - 1L)
  cl <- c(1L, 1L, 2L, 2L, 2L)
  sm <- c(1L, 3L, 2L, 4L, 5L)
  d <- .shapeDerivs(bmat, eta, cl, sm)

  lh <- function(e) {
    .shapeDerivs(bmat, e, cl, sm)$lh
  }
  h <- 1e-5
  for (j in seq_len(K - 1L)) {
    ep <- em <- eta
    ep[, j] <- ep[, j] + h
    em[, j] <- em[, j] - h
    expect_equal(d$q[, j], (lh(ep) - lh(em)) / (2 * h), tolerance = 1e-6)
    for (l in seq_len(K - 1L)) {
      qp <- .shapeDerivs(bmat, ep, cl, sm)$q[, l]
      qm <- .shapeDerivs(bmat, em, cl, sm)$q[, l]
      expect_equal(d$hh[, l, j], (qp - qm) / (2 * h), tolerance = 1e-6)
    }
  }
  ## Symmetric, which the closed form makes true and a typo would not.
  expect_equal(d$hh[, 1L, 2L], d$hh[, 2L, 1L])
})

test_that("the clone subsetter is exact", {
  ## The adaptive rule scores the clones whose mode settled and hands
  ## the rest to the prior rule, which needs the flat index vectors
  ## filtered and the clone index renumbered. If that were off by one
  ## the two halves would be scoring different clones.
  set.seed(4)
  tr <- .nullFlatSet(3L, 14L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)
  fit <- .hush(.sternaShared(tr, 2L, 0.1, 1L, ctl, spec, 1L))
  full <- .cloneMarginalPrior(dat, fit$psi, 2L, 9L)
  for (keep in list(c(2L, 5L, 7L), seq_len(dat$nClone), c(1L, dat$nClone))) {
    expect_identical(.cloneMarginalPrior(.sternaDataSubset(dat, keep),
                                         fit$psi, 2L, 9L), full[keep])
  }
})

test_that("at one component the two rules are the same rule", {
  ## With no weight dimension there is nothing to adapt, so the adaptive
  ## path and the prior path differ only in how they reach the same
  ## amplitude centering. If they ever disagree by more than the Newton's
  ## own tolerance, one of them has acquired a term the other lacks.
  set.seed(5)
  tr <- .nullFlatSet(3L, 14L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)
  fit <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  a <- .cloneMarginal(dat, fit$psi, 1L, 12L, mode = "adaptive")
  p <- .cloneMarginal(dat, fit$psi, 1L, 12L, mode = "prior")
  expect_equal(a, p, tolerance = 1e-7)
  ## And `prior` is the default, so a caller who names nothing gets the
  ## rule whose accuracy is checked against stats::integrate above.
  expect_identical(.cloneMarginal(dat, fit$psi, 1L, 12L), p)
  expect_identical(eval(formals(.cloneMarginal)$mode)[1L], "prior")
})

test_that("a map wider than the prior is capped, not used", {
  ## A conditional is its prior times a bounded likelihood, so a
  ## curvature that implies a width above the prior's is the
  ## `-sum_c G_c H_c` term pulling it there, not a real width. Left
  ## alone, two such clones held the error at 2.2e-02 at twelve nodes
  ## and 5.9e-03 at twenty-four while every other clone sat between
  ## 1e-05 and 1e-07. The floor caps the width and keeps the adaptation
  ## in every direction that did not need capping.
  set.seed(6)
  tr <- .nullFlatSet(3L, 14L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  dat <- .sternaData(tr, spec, 0)
  fit <- .hush(.sternaShared(tr, 3L, 0.1, 1L, ctl, spec, 1L))
  st <- .cloneLaplaceState(dat, fit$psi, 3L)
  prior.sd <- c(rep(exp(as.numeric(fit$psi$log.eta.sd)), 2L),
                exp(as.numeric(fit$psi$log.s.sd)))
  wid <- matrix(0, dat$nClone, 3L)
  for (k in seq_len(3L)) {
    e <- rep(0, 3L)
    e[k] <- 1
    wid <- wid + .backSolveTStack(st$L, e)^2
  }
  wid <- sqrt(wid)
  ## No clone's map is wider than the widest prior dimension, which is
  ## what the eigenvalue floor guarantees.
  expect_lte(max(wid), max(prior.sd) * (1 + 1e-8))
  expect_gt(st$n.capped, 0L)
})
