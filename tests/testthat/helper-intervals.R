## A cohort generated from the `sterna` model itself, and a fit placed
## exactly at the parameters that generated it.
##
## This is what lets the per-clone intervals be tested against their own
## stated claim. They are conditional on the shared parameters being
## known, so a coverage simulation that refits would be measuring the
## interval and the estimation of the basis together and could not
## separate them. Here the shared parameters are the truth, the clone
## estimates sit at their conditional modes, and the only thing left to
## measure is whether an interval covers the weight that generated the
## counts.

#' Draw a cohort from the sterna model at known shared parameters
#'
#' @param n.unit Groups.
#' @param n.clone Clones.
#' @param K Components.
#' @param times Sampling days.
#' @param seed Seed. No default.
#' @param depth Templates per sample.
#' @param theta Dispersion.
#' @param eta.sd Prior spread of the weight logits.
#' @param s.mu,s.sd Prior mean and spread of log amplitude.
#' @param spline.dim Spline basis dimension.
#' @param height Per-component multiplier on the log-coefficient profile,
#'   length `K`. `NULL` gives every component the same profile and so the
#'   same peak height, which is what the coverage numbers on record were
#'   measured at.
#'
#'   Equal peaks are a special case and a dangerous one. Canonicalization
#'   divides component \eqn{k} by its own peak \eqn{c_k}, and the
#'   canonical weights are \eqn{\mathrm{softmax}(\eta + \log c)}, so at
#'   equal \eqn{c_k} they coincide with the fitted weights and every
#'   quantity that should be evaluated at one is indistinguishable from
#'   the other. A shipped bug lived in exactly that gap: the weight
#'   intervals used the Jacobian at the fitted weights, which on a fit
#'   with peaks spanning 28,000-fold put 209 of 600 clone-component
#'   standard errors out by more than a factor of two, some of them to
#'   zero width, while every fixture here reported agreement.
#' @param likelihood Which observation model the counts are drawn from.
#'   `"beta-binomial"` draws out of the depth, so the simulated
#'   frequencies have to be below one and this refuses if they are not.
#' @param phi Beta-binomial concentration. `NULL` gives `2 * depth`,
#'   which is an overdispersion factor of 1.5 and is the magnitude the
#'   parameter actually lives at: it is not scale-free.
#' @param shuffle Permute which component gets which hump time, so the
#'   canonical ordering by peak time is **not** the identity. Every
#'   fixture had an increasing hump sequence and therefore an identity
#'   permutation, which left all three fitted-to-canonical conversions
#'   untested: reversing the per-component standard error columns
#'   outright at `K = 3` passed the whole suite.
#' @return A list with the `TrajectorySet`, the spec, the `psi` that
#'   generated it, and the drawn per-clone truth.
.ciSim <- function(n.unit, n.clone, K, times, seed, depth = 3e4,
                   theta = 20, eta.sd = 1.2, s.mu = -8, s.sd = 1.5,
                   spline.dim = 10L, height = NULL, shuffle = FALSE,
                   likelihood = c("nbinom", "beta-binomial"), phi = NULL) {
  likelihood <- match.arg(likelihood)
  withr::with_seed(seed, {
    spec <- .psplineSpec(range(times), spline.dim, 3L, 2L)
    ## One hump per component, at a different time, so the components are
    ## distinguishable and a weight is identifiable from the counts.
    ctr <- seq(0.2, 0.8, length.out = K)
    if (isTRUE(shuffle)) {
      ## A fixed derangement, so the hump times are not increasing in k
      ## and `order(peak)` has something to do.
      ctr <- ctr[c(seq_len(K)[-1L], 1L)]
    }
    amp <- if (is.null(height)) rep(2.5, K) else {
      stopifnot(length(height) == K)
      height
    }
    u <- seq(0, 1, length.out = spline.dim)
    gk <- .centerRows(t(vapply(seq_len(K), function(k) {
      amp[k] * exp(-0.5 * ((u - ctr[k]) / 0.13)^2)
    }, numeric(spline.dim))))
    eta.mu <- rep(0, max(K - 1L, 0L))
    eta <- matrix(stats::rnorm(n.clone * max(K - 1L, 0L), 0, eta.sd),
                  n.clone, max(K - 1L, 0L))
    ls <- stats::rnorm(n.clone, s.mu, s.sd)
    p <- .softmaxWeights(eta, K)
    units <- sprintf("s%02d", seq_len(n.unit))
    ids <- sprintf("c%05d", seq_len(n.clone))
    bm <- .basisDesign(spec, times) %*% t(exp(gk))
    ## The frequency, which is what the beta-binomial's parameter is, and
    ## the mean count, which is what the negative binomial's is. The model
    ## produces the first and the second is the first times the depth.
    freq <- exp(ls) * (p %*% t(bm))
    if (max(freq) >= 1) {
      stop("simulated frequencies reach ", signif(max(freq), 4),
           "; a beta-binomial needs them below one")
    }
    mu <- depth * freq
    phi <- if (is.null(phi)) 2 * depth else phi
    draw <- function(m, f) {
      if (identical(likelihood, "beta-binomial")) {
        VGAM::rbetabinom.ab(length(f), size = depth, shape1 = f * phi,
                            shape2 = (1 - f) * phi)
      } else {
        stats::rnbinom(length(m), size = theta, mu = m)
      }
    }
    rows <- do.call(rbind, lapply(seq_along(times), function(j) {
      do.call(rbind, lapply(units, function(uu) data.frame(
        sample = paste0(uu, "_t", times[j]), clone = ids,
        count = draw(mu[, j], freq[, j]),
        stringsAsFactors = FALSE)))
    }))
    meta <- data.frame(row.names = unique(rows$sample),
                       day = rep(times, each = n.unit), depth = depth,
                       subject = rep(units, times = length(times)))
    tr <- suppressWarnings(suppressMessages(combineTrajectories(
      rows, sample.meta = meta,
      clone.key = cloneKey("exact", clone.call = "clone"),
      time.by = "day", sample.by = "sample", depth.by = "depth",
      count.by = "count", group.by = "subject", min.timepoints = 2L)))
    list(tr = tr, spec = spec, K = K, eta = eta, ls = ls, p = p, ids = ids,
         likelihood = likelihood, phi = phi, freq = freq,
         psi = list(log.gamma = gk, eta.mu = eta.mu,
                    log.eta.sd = log(eta.sd), s.mu = s.mu,
                    log.s.sd = log(s.sd),
                    log.theta = log(if (identical(likelihood, "beta-binomial")) phi else theta)))
  })
}

## `.ciModes()` lived here and is now `.cloneModes()` in
## R/quadrature-adaptive.R, because `.recoveryHoldout()` needs the same
## thing and a package that needs a function should not keep its only
## implementation in a test helper.
.ciModes <- function(...) .cloneModes(...)


#' A fit sitting exactly at the parameters that generated the data
#'
#' No optimizer runs. The shared parameters are the truth and the clone
#' estimates are their conditional modes given it, which is the point
#' the interval claims to describe.
#'
#' @param s Output of [.ciSim()].
#' @param lambda Penalty weight recorded in the config.
.ciFitAtTruth <- function(s, lambda = 0) {
  K <- s$K
  dat <- .sternaData(s$tr, s$spec, lambda)
  ## `.ciModes()`, not `.cloneLaplaceState()`: see that function's note.
  theta <- exp(s$psi$log.theta)
  bmat <- dat$B %*% t(exp(.centerRows(s$psi$log.gamma)))
  prec <- c(rep(1 / exp(s$psi$log.eta.sd)^2, max(K - 1L, 0L)),
            1 / exp(s$psi$log.s.sd)^2)
  pmean <- c(s$psi$eta.mu[seq_len(K - 1L)], s$psi$s.mu)
  v <- .ciModes(dat, bmat, dat$clone, dat$sample, dat$count, theta, prec,
                pmean, K)
  p <- .softmaxWeights(v[, seq_len(K - 1L), drop = FALSE], K)
  cn <- .canonicalizeFit(.centerRows(s$psi$log.gamma), p, exp(v[, K]),
                         s$spec, 512L)
  rn <- rownames(s$tr)
  dimnames(cn$beta) <- list(rn, paste0("b", seq_len(s$K)))
  rownames(cn$basis.par) <- paste0("b", seq_len(s$K))
  names(cn$scale) <- rn
  methods::new("SternaFit",
    engine = "sterna", methodVersion = .methodVersion("fit.sterna"),
    config = list(engine = "sterna", n.basis = s$K, lambda = lambda,
                  basis.spec = unclass(s$spec), grid.size = 512L),
    basisSpec = unclass(s$spec), basisPar = cn$basis.par, beta = cn$beta,
    scale = cn$scale, dispersion = exp(s$psi$log.theta), K = s$K,
    timeMap = list(peak = cn$peak, order = cn$order),
    convergence = list(objective = NA_real_, status = 0L,
                       gradient.norm = 0,
                       prior = list(eta.mu = s$psi$eta.mu,
                                    eta.sd = exp(s$psi$log.eta.sd),
                                    s.mu = s$psi$s.mu,
                                    s.sd = exp(s$psi$log.s.sd))),
    seed = 1L, sdreport = NULL, data = s$tr, provenance = list())
}

#' The drawn truth, in the parameterization the fit reports
#'
#' One function, used by every oracle that needs it. It was written out
#' twice, and the second copy was not updated when the first was: the
#' coverage simulation moved to the canonical truth while the posterior
#' rule's error-rate oracle kept comparing `s$p[, ord]`, the true weights
#' in the fitted parameterization merely permuted. Those differ by up to
#' 0.28 at a 3.17-fold peak spread, which took the measured
#' false-assignment rate from 0.0033 to 0.2169 against a nominal 0.0250.
#'
#' @param s Output of [.ciSim()].
#' @param fit Output of [.ciFitAtTruth()] on `s`.
#' @return A clone by `K` matrix in canonical component order, rows
#'   aligned to `rownames(fit@beta)`.
.ciCanonTruth <- function(s, fit) {
  canon <- .canonicalizeFit(.centerRows(s$psi$log.gamma), s$p, exp(s$ls),
                            s$spec, as.integer(fit@config$grid.size))
  canon$beta[match(rownames(fit@beta), s$ids), , drop = FALSE]
}

#' Coverage of the per-clone weight intervals, at known shared parameters
#'
#' @param n.unit,n.clone,K,times,seed Passed to [.ciSim()].
#' @param level Interval level.
#' @return A list with the overall and per-component coverage, the
#'   coverage by how narrow the interval is, and the mean width.
.ciCoverage <- function(n.unit, n.clone, K, times, seed, level = 0.95,
                        height = NULL, shuffle = FALSE) {
  s <- .ciSim(n.unit, n.clone, K, times, seed, height = height,
              shuffle = shuffle)
  fit <- .ciFitAtTruth(s)
  w <- cloneWeights(fit, intervals = TRUE, level = level)
  lo <- attr(w, "lower")
  up <- attr(w, "upper")
  truth <- .ciCanonTruth(s, fit)
  hit <- truth >= lo & truth <= up
  se <- attr(w, "se")[, 1L]
  q <- cut(se, stats::quantile(se, 0:4 / 4), include.lowest = TRUE,
           labels = FALSE)
  list(
    coverage = mean(hit),
    per.component = colMeans(hit),
    by.quartile = as.vector(tapply(rowMeans(hit), q, mean)),
    width = mean(up - lo),
    n.clone = nrow(w)
  )
}

#' Exact per-clone standard errors by numeric differentiation
#'
#' The oracle for [.cloneWeightIntervals()]. The Jacobian comes from
#' `numDeriv` applied to a map written out here from the model, so the
#' only thing shared with the code under test is the conditional
#' covariance itself.
#'
#' The map is the whole chain the reported quantities come from: fitted
#' logits to fitted weights by softmax, times each component's own peak
#' height, renormalized, reordered by peak time. Writing it out is the
#' point. Comparing against the package's own softmax would re-check the
#' softmax and miss the canonicalization, which is where the error was.
#'
#' @param fit A converged `sterna` fit.
#' @param idx Clone row indices to score.
#' @return A list with `weight` (length(idx) by K exact standard errors,
#'   in canonical component order), `amplitude` (exact standard error of
#'   log canonical amplitude), and `peaks` / `order` for reporting.
.ciExactSe <- function(fit, idx) {
  K <- fit@K
  psi <- .fitPsi(fit)
  spec <- structure(fit@basisSpec, class = "sternaBasisSpec")
  ord <- as.integer(fit@timeMap$order)

  ## The expansion point and the covariance come from the SAME call, as a
  ## matched pair. This used to take `v` from `.cloneLaplaceState()` and
  ## `sigma` from `.cloneConditionalCov()`, which read the same stale `A`
  ## the implementation did, so the oracle reproduced the shipped number
  ## to every printed digit while both were evaluated at a point the fit
  ## does not report. That is the common-mode failure an oracle written
  ## by the author of the code is for: it has to come at the quantity
  ## from a direction the code does not.
  cv <- .cloneConditionalCov(fit)
  sigma <- cv$sigma
  v <- cv$v

  ## Peak heights on the fit's OWN grid, not a hardcoded 512. The grid is
  ## part of the definition of c_k, so an oracle on a different grid
  ## describes a different canonicalization: at `grid.size = 24` the two
  ## disagree by 1.4e-05, which exceeds the tolerance the tests assert.
  grid <- seq(spec$raw.range[1L], spec$raw.range[2L],
              length.out = as.integer(fit@config$grid.size))
  cvec <- apply(.evalBasis(spec, .centerRows(psi$log.gamma), grid), 2L, max)

  fmap <- function(eta) {
    p <- c(exp(eta), 1)
    p <- p / sum(p)
    u <- p * cvec
    (u / sum(u))[ord]
  }
  gmap <- function(vv) {
    p <- c(exp(vv[-K]), 1)
    p <- p / sum(p)
    vv[K] + log(sum(p * cvec))
  }
  km <- seq_len(K - 1L)

  wse <- t(vapply(idx, function(i) {
    if (K == 1L) return(0)
    J <- numDeriv::jacobian(fmap, v[i, km])
    S <- matrix(sigma[i, km, km], K - 1L, K - 1L)
    sqrt(diag(J %*% S %*% t(J)))
  }, numeric(K)))
  ase <- vapply(idx, function(i) {
    g <- numDeriv::grad(gmap, v[i, ])
    sqrt(drop(g %*% matrix(sigma[i, , ], K, K) %*% g))
  }, numeric(1L))

  list(weight = wse, amplitude = ase, peaks = cvec, order = ord,
       spread = max(cvec) / min(cvec), newton.step = cv$newton.step)
}
