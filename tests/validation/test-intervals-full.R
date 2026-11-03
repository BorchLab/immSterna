## The per-clone intervals at the cohort sizes the numbers in their
## documentation were measured at, plus the one comparison `make test`
## cannot afford: against the exact conditional posterior, computed by
## nested one-dimensional quadrature.
##
## Two separate claims, and they fail in different directions.
##
## Coverage is the statistic's own claim and is simulated under the
## condition the interval is stated under: shared parameters known, clone
## estimates at their conditional modes.
##
## The comparison against the exact posterior is a calibration, not an
## equality. The reported interval is a delta-method width from a
## Gaussian approximation; the exact posterior sd is a different number
## and is meant to be. What matters is the size of the gap and which
## clones carry it.

## The generators resolve internals through their own enclosure, but a
## test file does not, so the few internals used directly are named.
.cloneWeightIntervals <- immSterna:::.cloneWeightIntervals
.cloneConditionalCov <- immSterna:::.cloneConditionalCov
.cloneLaplaceState <- immSterna:::.cloneLaplaceState
.sternaData <- immSterna:::.sternaData
.centerRows <- immSterna:::.centerRows

test_that("intervals cover at close to nominal, at the measured sizes", {
  times <- c(0, 14, 30, 60, 90, 180)
  res <- do.call(rbind, lapply(c(2L, 3L), function(K) {
    do.call(rbind, lapply(1:5, function(s) {
      got <- .ciCoverage(6L, 600L, K, times, seed = 500L + 10L * K + s)
      data.frame(K = K, seed = s, n = got$n.clone,
                 coverage = got$coverage, width = got$width,
                 narrow = got$by.quartile[1L],
                 wide = got$by.quartile[4L])
    }))
  }))
  for (K in unique(res$K)) {
    k <- res[res$K == K, ]
    cat(sprintf("\n  K=%d, %d clones: coverage %s (mean %.4f), narrowest quartile %.3f, widest %.3f\n",
                K, k$n[1L], paste(sprintf("%.4f", k$coverage), collapse = " "),
                mean(k$coverage), mean(k$narrow), mean(k$wide)))
  }
  ## Nominal is 0.95. The binomial standard error at 600 clones is about
  ## 0.009 per component, so a mean over five seeds is tight. The band is
  ## asymmetric on purpose: over-coverage from a Gaussian approximation
  ## to a skewed conditional is not what this model does, and if it ever
  ## appears it is worth stopping for.
  for (K in unique(res$K)) {
    k <- res[res$K == K, ]
    expect_gt(mean(k$coverage), 0.90)
    expect_lt(mean(k$coverage), 0.97)
  }
  ## And the direction of the shortfall, which was measured rather than
  ## assumed and came out the opposite way round to the *marginal*
  ## Laplace error in this model. A wide interval means a weight the
  ## clone's own counts barely pin down, the conditional there is least
  ## Gaussian, and that is where coverage is lost: narrowest quartile
  ## 0.963 at two components and 0.932 at three, widest 0.923 and 0.933,
  ## so the gap is a two-component observation and is level at three.
  ## So the widest quartile has to be the one at or below nominal.
  expect_lt(mean(res$wide), 0.95)
})

test_that("the Gaussian width is close to the exact conditional posterior", {
  ## Exact: the clone's conditional density written from `stats::dnbinom`
  ## and `stats::dnorm` alone, integrated in two nested calls to
  ## `stats::integrate` over a window centered and scaled on the mode and
  ## its curvature. Centering is not cosmetic. An untransformed fixed
  ## window misses the peak entirely and the comparison then reports a
  ## failure of the rule rather than of the window.
  ##
  ## Measured on a converged 1058-clone two-component fit, over eight
  ## clones spanning the range of how well they are identified: the ratio
  ## of reported to exact runs 0.784 to 1.077.
  s <- .ciSim(6L, 400L, 2L, c(0, 14, 30, 60, 90, 180), seed = 601L)
  fit <- .ciFitAtTruth(s)
  ci <- .cloneWeightIntervals(fit)
  dat <- .sternaData(s$tr, s$spec, 0)
  st <- .cloneLaplaceState(dat, s$psi, 2L)
  cv <- .cloneConditionalCov(fit)
  bmat <- dat$B %*% t(exp(.centerRows(s$psi$log.gamma)))
  theta <- exp(s$psi$log.theta)
  eta.mu <- s$psi$eta.mu
  eta.sd <- exp(s$psi$log.eta.sd)
  s.mu <- s$psi$s.mu
  s.sd <- exp(s$psi$log.s.sd)

  ## logit(canonical beta_1) is affine in the fitted eta with slope +-1,
  ## so the exact posterior of the reported weight is an exact function
  ## of the exact posterior of eta.
  lg <- stats::qlogis(pmin(pmax(fit@beta[, 1L], 1e-12), 1 - 1e-12))
  fitl <- stats::lm(lg ~ st$v[, 1L])
  cst <- unname(stats::coef(fitl)[1L])
  sgn <- unname(stats::coef(fitl)[2L])
  expect_equal(abs(sgn), 1, tolerance = 1e-6)
  expect_lt(stats::sd(stats::resid(fitl)), 1e-6)

  exact.sd <- function(i) {
    r <- which(dat$clone == i)
    y <- dat$count[r]
    dp <- dat$depth[r]
    b1 <- bmat[dat$sample[r], 1L]
    b2 <- bmat[dat$sample[r], 2L]
    lf <- function(eta, ls) {
      p1 <- stats::plogis(eta)
      mu <- dp * exp(ls) * (p1 * b1 + (1 - p1) * b2)
      sum(stats::dnbinom(y, size = theta, mu = mu, log = TRUE)) +
        stats::dnorm(eta, eta.mu, eta.sd, log = TRUE) +
        stats::dnorm(ls, s.mu, s.sd, log = TRUE)
    }
    m <- st$v[i, ]
    S <- matrix(cv$sigma[i, , ], 2L, 2L)
    w1 <- sqrt(S[1L, 1L])
    w2 <- sqrt(S[2L, 2L])
    lmax <- lf(m[1L], m[2L])
    inner <- function(eta, g) {
      vapply(eta, function(e) {
        stats::integrate(
          function(ls) {
            g(e) * exp(vapply(ls, function(l) lf(e, l), 0) - lmax)
          },
          m[2L] - 9 * w2, m[2L] + 9 * w2, rel.tol = 1e-10)$value
      }, 0)
    }
    mom <- function(g) {
      stats::integrate(function(e) inner(e, g), m[1L] - 9 * w1,
                       m[1L] + 9 * w1, rel.tol = 1e-9)$value
    }
    Z <- mom(function(e) 1)
    m1 <- mom(function(e) stats::plogis(sgn * e + cst)) / Z
    m2 <- mom(function(e) stats::plogis(sgn * e + cst)^2) / Z
    sqrt(max(m2 - m1^2, 0))
  }

  rk <- order(ci$se[, 1L])
  pick <- rk[round(seq(1, length(rk), length.out = 8L))]
  ex <- vapply(pick, exact.sd, numeric(1L))
  ratio <- ci$se[pick, 1L] / ex
  cat("\n  clone    beta    reported     exact   ratio\n")
  for (j in seq_along(pick)) {
    cat(sprintf("  %5d %7.4f  %9.3e %9.3e  %6.3f\n", pick[j],
                fit@beta[pick[j], 1L], ci$se[pick[j], 1L], ex[j], ratio[j]))
  }
  cat(sprintf("  ratio range %.3f to %.3f\n", min(ratio), max(ratio)))

  ## Within about a quarter either way across the whole range. A wrong
  ## Jacobian, a transposed covariance or the observed Hessian in place
  ## of the expected information all leave this band by far more.
  expect_gt(min(ratio), 0.6)
  expect_lt(max(ratio), 1.4)

  ## No assertion on the sign of the gap, deliberately. It is not stable
  ## across cohorts: median ratio 0.911 on the fitted 1058-clone
  ## regression cohort and 1.049 on this one, drawn from the model at
  ## known parameters. An earlier version of this file asserted the
  ## reported width is short at the median and passed by 0.0015, which is
  ## a coin flip on the next seed rather than a measurement.
  ##
  ## The width is not the claim anyway. Coverage is, and it is measured
  ## above, where the shortfall is consistent across seeds and both
  ## component counts.
  cat(sprintf("  median ratio %.3f (not asserted; see the comment)\n",
              stats::median(ratio)))
})
