#' @importFrom stats nlminb rnorm sd
#' @importFrom RTMB MakeADFun dnorm pbeta sdreport
NULL

#' Control the sterna engine
#'
#' @section Which likelihood:
#' `"nbinom"`, the default, models the count with the sample's depth as a
#' log offset. `"beta-binomial"` models it as drawn out of the depth,
#' which is literally what a repertoire sample is, and that exactness is
#' a real argument for it. It is not the default, and the reasons are
#' measured rather than argued. All four numbers below are asserted in
#' `test-likelihood-betabinom.R`.
#'
#' \describe{
#'   \item{`phi` is not scale-free}{The beta-binomial's overdispersion
#'     relative to a binomial is \eqn{(n+\varphi)/(1+\varphi)}, which
#'     depends on the depth. At \eqn{\varphi = 3\times10^4} the factor
#'     is 1.10, 2.00 and 11.00 at depths \eqn{3\times10^3},
#'     \eqn{3\times10^4} and \eqn{3\times10^5}, so one concentration
#'     cannot describe a cohort whose depths differ a hundredfold.
#'     \eqn{\theta} is multiplicative in the mean and is therefore the
#'     same assumption at every depth.}
#'   \item{so it has to be enormous before it is sane}{At
#'     \eqn{\varphi = 50}, a \eqn{3\times10^5}-template sample with a
#'     true frequency of \eqn{2\times10^{-4}} has an expected count of
#'     60 and puts **92 percent** of its mass on zero. The fitted
#'     \eqn{\varphi} lands at roughly twice the depth, which is where
#'     the starting value is put for that reason.}
#'   \item{it disagrees about which clones are variable}{On the frequency
#'     scale its coefficient of variation goes as
#'     \eqn{1/\sqrt{\mu\varphi}}, so a rare clone is modeled as
#'     unboundedly more variable in relative terms. The negative
#'     binomial's tends to the constant \eqn{1/\sqrt\theta}, which is
#'     the standard assumption and the `edgeR`/`DESeq2` idiom.}
#'   \item{and its domain is narrower}{A beta-binomial needs an expected
#'     frequency inside \eqn{(0,1)} and a count no larger than its
#'     depth. A negative binomial has neither restriction. The count
#'     contract is refused outright; the frequency is handled by the
#'     link, below.}
#' }
#'
#' @section What is estimated and what is integrated out:
#' The shared basis, the dispersion and the two prior widths are estimated.
#' The per-clone shape weights and amplitudes are random effects and are
#' integrated out by the Laplace approximation, which is what makes the
#' shared parameters consistent. See the engine's source for the measured
#' bias of the alternative.
#'
#' @param dispersion `"estimate"`, or a single positive number to hold the
#'   negative binomial dispersion fixed.
#' @param spline.dim Number of B-spline coefficients behind each component.
#'   Ten is enough for a smooth bump over a year of follow-up; the
#'   difference penalty, not this number, controls smoothness.
#' @param degree B-spline degree. 3 is cubic.
#' @param penalty.order Order of the difference penalty on the log
#'   coefficients.
#' @param init.jitter Standard deviation of the normal jitter applied to
#'   the initial log coefficients. Components initialized identically sit
#'   at a symmetric saddle and never separate, which is one of the two
#'   reasons `seed` has no default.
#' @param gamma.bound Bound on the log spline coefficients, which are
#'   centered and so should never approach it.
#' @param eta.bound Bound on the prior mean of the simplex parameters.
#' @param scale.bound Bounds on the prior mean of `log(s)`, as length 2.
#' @param likelihood `"nbinom"` or `"beta-binomial"`. See the section
#'   below. `"nbinom"` is the default and the reason is measured.
#' @param theta.bound Bounds on the log dispersion, as length 2. That is
#'   `log(theta)` under `"nbinom"` and `log(phi)` under
#'   `"beta-binomial"`, where the two mean different things and want
#'   different magnitudes: `theta` is scale-free and lands around 20 on
#'   this package's fixtures, while `phi` has to be of order the sample
#'   depth.
#' @param sd.bound Bounds on the log prior standard deviations, as
#'   length 2. The upper bound is not cosmetic. A prior allowed to become
#'   arbitrarily wide stops being a prior, and the inner Hessian of a
#'   clone with barely more observations than components then approaches
#'   singularity, at which point the Laplace term `log det H` and its
#'   derivatives stop being computable to any useful accuracy.
#' @param n.restart Number of times to restart the optimizer from its own
#'   result. The best objective across all attempts is kept, never the
#'   last, because a restart of a converged fit can and does walk off
#'   along a flat direction.
#' @param grad.tol Largest absolute gradient component reported without a
#'   warning. This is a diagnostic rather than a convergence test: see
#'   `sd.bound` for why a large value points at the Laplace term and not
#'   at the optimizer.
#' @param max.iter Maximum outer `nlminb` iterations.
#' @param rel.tol Relative convergence tolerance.
#' @param grid.size Grid defining `max_t b_k(t)` during canonicalization.
#' @param sdreport Compute a `TMB` `sdreport` for the shared parameters.
#'   Off by default because it is the expensive part of a large fit.
#' @param trace Print optimizer progress.
#' @return A named list.
#' @examples
#' sternaControl(spline.dim = 8L)
#' @export
sternaControl <- function(likelihood = c("nbinom", "beta-binomial"),
                          dispersion = "estimate",
                          spline.dim = 10L,
                          degree = 3L,
                          penalty.order = 2L,
                          init.jitter = 0.5,
                          gamma.bound = 30,
                          eta.bound = 30,
                          scale.bound = c(-40, 10),
                          theta.bound = c(log(1e-4), log(1e6)),
                          sd.bound = c(log(1e-3), log(10)),
                          n.restart = 2L,
                          grad.tol = 1e-2,
                          max.iter = 1000L,
                          rel.tol = 1e-10,
                          grid.size = 512L,
                          sdreport = FALSE,
                          trace = FALSE) {
  likelihood <- match.arg(likelihood)
  if (is.character(dispersion)) {
    dispersion <- match.arg(dispersion, "estimate")
  } else if (!is.numeric(dispersion) || length(dispersion) != 1L ||
             !is.finite(dispersion) || dispersion <= 0) {
    cli::cli_abort(c(
      "{.arg dispersion} must be {.val estimate} or one positive number.",
      x = "Got {.val {dispersion}}."
    ))
  }
  out <- list(
    likelihood = likelihood,
    dispersion = dispersion,
    spline.dim = .oneCount(spline.dim, "spline.dim"),
    degree = .oneCount(degree, "degree"),
    penalty.order = .oneCount(penalty.order, "penalty.order"),
    init.jitter = init.jitter, gamma.bound = gamma.bound,
    eta.bound = eta.bound, scale.bound = scale.bound,
    theta.bound = theta.bound, sd.bound = sd.bound,
    n.restart = .oneCount(n.restart, "n.restart"), grad.tol = grad.tol,
    max.iter = .oneCount(max.iter, "max.iter"),
    rel.tol = rel.tol, grid.size = .oneCount(grid.size, "grid.size"),
    sdreport = isTRUE(sdreport), trace = isTRUE(trace)
  )
  for (nm in c("init.jitter", "gamma.bound", "eta.bound", "rel.tol",
               "grad.tol")) {
    v <- out[[nm]]
    if (length(v) != 1L || !is.numeric(v) || !is.finite(v) || v <= 0) {
      cli::cli_abort("{.arg {nm}} must be one positive finite number, not {.val {v}}.")
    }
  }
  for (nm in c("scale.bound", "theta.bound", "sd.bound")) {
    v <- out[[nm]]
    if (length(v) != 2L || !is.numeric(v) || any(!is.finite(v)) || v[2L] <= v[1L]) {
      cli::cli_abort("{.arg {nm}} must be two finite increasing numbers, not {.val {v}}.")
    }
  }
  ## Classed so that a control cannot be handed to the wrong engine.
  structure(out, class = c("sternaControl", "list"))
}

#' Assemble the flat data the sterna objective tapes over
#'
#' @param x A [TrajectorySet-class].
#' @param spec A `sternaBasisSpec`.
#' @param lambda Penalty weight.
#' @return A named list of plain vectors and matrices.
#' @keywords internal
.sternaData <- function(x, spec, lambda) {
  fl <- .flattenTrajectories(x)
  tsamp <- as.numeric(SummarizedExperiment::colData(x)[[x@timeVar]])
  B <- .basisDesign(spec, tsamp)

  obs <- seq_along(fl$count)
  cens <- integer(0L)
  cens.q <- numeric(0L)
  if (!is.na(x@floorVar)) {
    fv <- fl$floor
    if (any(!is.finite(fv)) || any(fv < 1) || any(fv != round(fv))) {
      cli::cli_abort(c(
        "The detection floor in {.field {x@floorVar}} must be a whole number of at least 1.",
        x = "Saw {.val {signif(range(fv), 6)}}."
      ))
    }
    bad <- which(fl$count > 0 & fl$count < fv)
    if (length(bad)) {
      cli::cli_abort(c(
        "{length(bad)} observation{?s} ha{?s/ve} a positive count below the detection floor.",
        x = "For example count {.val {fl$count[bad[1L]]}} under floor {.val {fv[bad[1L]]}}.",
        i = "A floor says what could have been reported, so a count beneath
             it contradicts the floor rather than refining it."
      ))
    }
    cens <- which(fl$count == 0 & fv > 1)
    obs <- setdiff(obs, cens)
    cens.q <- fv[cens] - 1
    if (length(cens)) {
      bound <- cens.q * log(fl$depth[cens]) - lgamma(cens.q + 1)
      if (max(bound) > 650) {
        i <- which.max(bound)
        cli::cli_abort(c(
          "A detection floor of {.val {fv[cens][i]}} is too large to
           integrate at a depth of {.val {fl$depth[cens][i]}}.",
          x = "The censored tail would exponentiate a ratio of up to
               {.val {signif(max(bound), 4)}} on the log scale, and
               {.val 709} overflows.",
          i = "The bound is {.code q log(n) - lgamma(q + 1)} with
               {.code q} the floor minus one, which is the worst case
               over the dispersion. It allows a floor of about 80 at a
               depth of 3e5 and more at shallower depths.",
          i = "Treat the floor as a measured zero instead, by leaving
               {.arg floor.by} unset, if that is what it means."
        ))
      }
    }
  }

  list(
    clone = fl$clone, sample = fl$sample, count = fl$count,
    depth = fl$depth, log.depth = log(fl$depth),
    B = B, D = .basisPenalty(spec),
    lambda = lambda, obs = obs, cens = cens, cens.q = cens.q,
    lgy1 = lgamma(fl$count[obs] + 1),
    nClone = fl$nClone, nSample = fl$nSample, nObs = length(fl$count)
  )
}

#' Center the rows of a coefficient matrix to sum to zero
#'
#' Fixes the geometric mean of each component's coefficients at one, which
#' is what makes the per-component scales identifiable. Written as a loop
#' over columns rather than `rowMeans` so that the same code runs on a
#' taped matrix and a plain one.
#'
#' @param lg A `K` by `P` matrix.
#' @return The same shape, with every row summing to zero.
#' @keywords internal
.centerRows <- function(lg) {
  P <- ncol(lg)
  m <- 0
  for (j in seq_len(P)) m <- m + lg[, j]
  lg - m / P
}

#' Log expected counts under the sterna model
#'
#' Written as vectorized arithmetic over flat index vectors with the only
#' loops running over `K`, which is a handful.
#'
#' @param dat Output of [.sternaData()].
#' @param p Parameter list.
#' @param K Number of components.
#' @return A vector of log expected counts, one per flat observation.
#' @keywords internal
.sternaLogMu <- function(dat, p, K) {
  bmat <- dat$B %*% t(exp(.centerRows(p$log.gamma)))
  cl <- dat$clone
  sm <- dat$sample
  num <- bmat[sm, K]
  den <- rep(1, dat$nClone)
  if (K > 1L) {
    ex <- exp(p$eta)
    for (k in seq_len(K - 1L)) {
      num <- num + ex[cl, k] * bmat[sm, k]
      den <- den + ex[, k]
    }
  }
  dat$log.depth + p$log.s[cl] + log(num) - log(den[cl])
}

#' Negative binomial log density in the mean and size parameterization
#'
#' \deqn{\log f(y) = \log\Gamma(y+\theta) - \log\Gamma(\theta) -
#'   \log\Gamma(y+1) + \theta\log\frac{\theta}{\theta+\mu} +
#'   y\log\frac{\mu}{\theta+\mu}}
#'
#' @param y Observed counts.
#' @param log.mu Log expected counts.
#' @param theta Dispersion, strictly positive.
#' @param lgy1 Precomputed `lgamma(y + 1)`, which is constant data.
#' @return A vector of log densities.
#' @keywords internal
.dnbinomLog <- function(y, log.mu, theta, lgy1) {
  lt <- log(theta)
  ## theta + mu, computed so that an underflowing mu gives log(theta),
  ## which is the right answer, instead of propagating a zero into the
  ## log above. No branch, so the tape is unaffected.
  lden <- log(theta + exp(log.mu))
  lgamma(y + theta) - lgamma(theta) - lgy1 +
    theta * (lt - lden) + y * (log.mu - lden)
}

#' Negative binomial lower tail on the log scale
#'
#' Sums the mass function, with the \eqn{j = 0} term factored out, rather
#' than taking the log of a tail probability. `q` is a detection floor
#' minus one, a small whole number, so the sum is a handful of terms.
#'
#' @param q Whole-number upper limits.
#' @param log.mu Log expected counts.
#' @param theta Dispersion.
#' @return A vector of log probabilities.
#' @keywords internal
.pnbinomLog <- function(q, log.mu, theta) {
  qmax <- max(q)
  l0 <- .dnbinomLog(0, log.mu, theta, 0)
  acc <- 1
  if (qmax >= 1L) {
    for (j in seq_len(qmax)) {
      keep <- as.numeric(j <= q)
      ## Masked inside the exponent too; see `.pbetabinomLog()` for why.
      lj <- .dnbinomLog(j, log.mu, theta, lgamma(j + 1))
      acc <- acc + keep * exp(keep * (lj - l0))
    }
  }
  l0 + log(acc)
}

#' The sterna negative joint log density, as a closure over its data
#'
#' @param dat Output of [.sternaData()].
#' @param K Number of components.
#' @return A function of the parameter list.
#' @keywords internal
.sternaNll <- function(dat, K, likelihood = "nbinom") {
  K <- as.integer(K)
  force(dat)
  likelihood <- match.arg(likelihood, c("nbinom", "beta-binomial"))
  bb <- if (identical(likelihood, "beta-binomial")) .betabinomData(dat)
  function(p) {
    log.mu <- .sternaLogMu(dat, p, K)
    theta <- exp(p$log.theta)

    nll <- 0
    if (identical(likelihood, "beta-binomial")) {
      lp <- log.mu - dat$log.depth
      log.p <- lp - log(1 + exp(lp))
      if (length(dat$obs)) {
        nll <- nll - sum(.dbetabinomLog(dat$count[dat$obs], log.p[dat$obs],
                                        dat$depth[dat$obs], theta,
                                        bb$lchoose.ny))
      }
      if (length(dat$cens)) {
        nll <- nll - sum(.pbetabinomLog(dat$cens.q, log.p[dat$cens],
                                        dat$depth[dat$cens], theta,
                                        bb$lchoose.nj))
      }
    } else {
      if (length(dat$obs)) {
        nll <- nll - sum(.dnbinomLog(dat$count[dat$obs], log.mu[dat$obs],
                                     theta, dat$lgy1))
      }
      if (length(dat$cens)) {
        nll <- nll - sum(.pnbinomLog(dat$cens.q, log.mu[dat$cens], theta))
      }
    }

    nll <- nll - sum(RTMB::dnorm(p$log.s, p$s.mu, exp(p$log.s.sd), log = TRUE))
    if (K > 1L) {
      esd <- exp(p$log.eta.sd)
      for (k in seq_len(K - 1L)) {
        nll <- nll - sum(RTMB::dnorm(p$eta[, k], p$eta.mu[k], esd, log = TRUE))
      }
    }

    DL <- p$log.gamma %*% t(dat$D)
    nll + dat$lambda * sum(DL * DL)
  }
}

#' Starting values for the sterna engine
#'
#' @param dat Output of [.sternaData()].
#' @param K Number of components.
#' @param control Output of [sternaControl()].
#' @return A named list of parameters.
#' @keywords internal
.sternaInit <- function(dat, K, control, likelihood = "nbinom") {
  n <- dat$nClone
  agg <- rowsum(cbind(dat$count, dat$depth), dat$clone, reorder = TRUE)
  if (nrow(agg) != n || !identical(as.integer(rownames(agg)), seq_len(n))) {
    cli::cli_abort(c(
      "Not every clone has an observable sample.",
      i = "{.fn .flattenTrajectories} should have made this impossible."
    ))
  }
  empty <- which(agg[, 1L] <= 0)
  if (length(empty)) {
    cli::cli_abort(c(
      "{length(empty)} clone{?s} ha{?s/ve} no positive count anywhere.",
      x = "For example row {.val {empty[1L]}}.",
      i = "Amplitude is unidentified for a clone that was never seen.
           Raise {.arg min.timepoints} in {.fn combineTrajectories}."
    ))
  }
  ls0 <- log(agg[, 1L] / agg[, 2L])
  mu0 <- dat$depth * exp(ls0[dat$clone])
  resid <- sum((dat$count - mu0)^2 - mu0)
  th0 <- if (resid > 0) sum(mu0^2) / resid else 1e3
  th0 <- min(max(th0, 1e-2), 1e3)

  if (identical(likelihood, "beta-binomial")) {
    nbar <- stats::median(dat$depth)
    disp <- sum((dat$count - mu0)^2) / max(sum(mu0), 1)
    disp <- max(disp, 1 + 1e-6)
    th0 <- min(max((nbar - disp) / (disp - 1), 1), 1e6)
  }

  ## reason: a single clone, or clones that happen to share an amplitude,
  ## give sd zero or NA, and a prior of width zero is not a prior.
  sd0 <- if (n > 1L) sd(ls0) else NA_real_
  if (!is.finite(sd0) || sd0 <= 0) sd0 <- 1

  lg <- matrix(rnorm(K * control$spline.dim, 0, control$init.jitter),
               nrow = K, ncol = control$spline.dim)
  ## Held fixed so that centering leaves no flat direction behind.
  lg[, 1L] <- 0

  list(
    log.gamma = lg,
    log.theta = log(th0),
    eta = matrix(0, nrow = n, ncol = max(K - 1L, 1L)),
    eta.mu = rep(0, max(K - 1L, 1L)),
    log.eta.sd = 0,
    log.s = ls0,
    s.mu = mean(ls0),
    log.s.sd = log(sd0)
  )
}

#' Build the taped sterna objective
#'
#' Exposed separately from the fit so that the gradient oracle can
#' differentiate the same tape the optimizer uses, rather than a reconstruction
#' of it.
#'
#' @param x A [TrajectorySet-class].
#' @param K Number of components.
#' @param lambda Penalty weight.
#' @param seed Seed for the initial jitter.
#' @param control Output of [sternaControl()].
#' @param random Integrate the clone parameters out by Laplace. `FALSE`
#'   leaves them in the objective, which is what the gradient oracle needs
#'   so that it differentiates a plain function rather than an inner
#'   optimization.
#' @param spec A `sternaBasisSpec` to use instead of one built from `x`.
#'   Needed whenever two objectives must share a basis. The knots are
#'   placed over the range of the sampling times in `x`, so an object
#'   holding a subset of the samples gives a *different* basis, and spline
#'   coefficients fitted under one are meaningless under the other.
#'   [selectK()] relies on this: it scores held-out clones under the
#'   coefficients a training fit produced.
#' @return A list with the `obj` from `RTMB::MakeADFun`, the `spec`, `dat`,
#'   `init`, `map`, the `lower` and `upper` bounds aligned to `obj$par`,
#'   and `K`.
#' @keywords internal
.sternaADFun <- function(x, K, lambda, seed, control, random = TRUE,
                         spec = NULL) {
  K <- .oneCount(K, "n.basis")
  if (K < 1L) {
    cli::cli_abort("{.arg n.basis} must be at least 1.")
  }
  if (K > nrow(x)) {
    cli::cli_abort(c(
      "{.arg n.basis} is {.val {K}} but there are only {.val {nrow(x)}} clones.",
      i = "A shared basis is estimated from clones, so it cannot have more
           components than there are trajectories."
    ))
  }
  if (length(lambda) != 1L || !is.numeric(lambda) || !is.finite(lambda) ||
      lambda < 0) {
    cli::cli_abort("{.arg lambda} must be one finite non-negative number, not {.val {lambda}}.")
  }
  tsamp <- as.numeric(SummarizedExperiment::colData(x)[[x@timeVar]])
  if (is.null(spec)) {
    spec <- .psplineSpec(range(tsamp), control$spline.dim, control$degree,
                         control$penalty.order)
  } else if (!inherits(spec, "sternaBasisSpec")) {
    cli::cli_abort("{.arg spec} must come from {.fn .psplineSpec}, not {.cls {class(spec)}}.")
  } else if (spec$spline.dim != control$spline.dim) {
    cli::cli_abort(c(
      "{.arg spec} has {.val {spec$spline.dim}} coefficients but
       {.arg control} asks for {.val {control$spline.dim}}.",
      i = "The map that pins the first coefficient of each component is
           built from {.arg control}, so the two have to agree."
    ))
  }
  dat <- .sternaData(x, spec, lambda)

  old <- .withSeed(seed)
  on.exit(.restoreSeed(old), add = TRUE)
  init <- .sternaInit(dat, K, control, control$likelihood)

  ## Column 1 is indices 1..K in column-major order.
  map <- list(log.gamma = factor(replace(seq_len(K * control$spline.dim),
                                         seq_len(K), NA)))
  re <- c("log.s", if (K > 1L) "eta")
  if (K == 1L) {
    ## With one component every clone has the same shape, so there is
    ## nothing for eta to say and nothing for its prior to describe.
    map$eta <- factor(rep(NA_integer_, length(init$eta)))
    map$eta.mu <- factor(NA_integer_)
    map$log.eta.sd <- factor(NA_integer_)
  }
  if (is.numeric(control$dispersion)) {
    init$log.theta <- log(control$dispersion)
    map$log.theta <- factor(NA_integer_)
  }

  obj <- RTMB::MakeADFun(.sternaNll(dat, K, control$likelihood), init,
                         map = map,
                         random = if (random) re else NULL, silent = TRUE)
  nm <- names(obj$par)
  lower <- rep(-Inf, length(nm))
  upper <- rep(Inf, length(nm))
  bnd <- list(
    log.gamma  = c(-control$gamma.bound, control$gamma.bound),
    eta        = c(-control$eta.bound, control$eta.bound),
    eta.mu     = c(-control$eta.bound, control$eta.bound),
    log.s      = control$scale.bound,
    s.mu       = control$scale.bound,
    log.theta  = control$theta.bound,
    log.eta.sd = control$sd.bound,
    log.s.sd   = control$sd.bound
  )
  for (p in names(bnd)) {
    lower[nm == p] <- bnd[[p]][1L]
    upper[nm == p] <- bnd[[p]][2L]
  }

  list(obj = obj, spec = spec, dat = dat, init = init, map = map,
       lower = lower, upper = upper, K = K, random = re)
}

#' Remember the last point the outer optimizer accepted
#'
#' The marginal objective is undefined wherever a clone's inner Hessian
#' leaves the positive-definite cone, and that boundary runs close to the
#' fitted point of any cohort carrying a weakly identified clone. There,
#' `nlminb` raises rather than returning: R refuses to pass it a
#' non-finite gradient. The attempt ends with nothing to show, and the
#' restarts then begin again from the initial values.
#'
#' @param obj An `RTMB` objective with random effects.
#' @return A list with `gr`, to pass to [stats::nlminb()] in place of
#'   `obj$gr`, and `state`, an environment whose `par` is the last point
#'   whose gradient could be evaluated, or `NULL`.
#' @keywords internal
.lastAcceptedIterate <- function(obj) {
  ## An environment rather than `<<-`, which this package does not use.
  state <- new.env(parent = emptyenv())
  state$par <- NULL
  state$n <- 0L
  list(
    state = state,
    gr = function(p) {
      g <- obj$gr(p)
      ## Handed back exactly as it came, shape and attributes included.
      ## The objective next to this boundary is chaotic enough that an
      ## identity holding only to a tolerance is not an identity.
      if (all(is.finite(g))) {
        state$par <- p
        state$n <- state$n + 1L
      }
      g
    }
  )
}

#' Does the reported gradient warrant a warning?
#'
#' Negated rather than written as `gnorm >= tol`, so that a gradient which
#' is not finite at the reported point warns instead of making the
#' condition `NA` and killing the fit on the test for it. That case is
#' reachable: an attempt can stop because the gradient where it stood
#' could not be evaluated, and the gradient recomputed there is then not
#' finite either. It is the loudest case there is, so it is the last one
#' that should abort on its own.
#'
#' @param gnorm Largest absolute gradient component, possibly not finite.
#' @param tol Tolerance from [sternaControl()].
#' @return `TRUE` when the fit should warn.
#' @keywords internal
.gradAlarm <- function(gnorm, tol) {
  !isTRUE(gnorm < tol)
}

#' Run the outer optimizer, restarting while the gradient is large
#'
#' @param built Output of [.sternaADFun()].
#' @param control Output of [sternaControl()].
#' @return The `nlminb` result, with `tries`, `gradient.norm`,
#'   `attempts.failed` (attempts that produced no usable point) and
#'   `attempts.raised` (attempts that stopped on a gradient that could
#'   not be evaluated, whether or not they had gained ground) added.
#' @keywords internal
.sternaOptimize <- function(built, control) {
  obj <- built$obj
  par <- obj$par
  ctl <- list(iter.max = control$max.iter,
              eval.max = control$max.iter * 2L,
              rel.tol = control$rel.tol,
              trace = if (control$trace) 1L else 0L)
  best <- NULL
  trace <- numeric(0L)
  ## Two counts, because an attempt that stopped on a gradient it could
  ## not evaluate is not the same event as an attempt that produced no
  ## usable objective. The first is the positive-definite boundary and
  ## the second includes a flat objective, and a reader needs to tell
  ## them apart.
  tally <- new.env(parent = emptyenv())
  tally$raised <- 0L
  barren <- 0L
  track <- .lastAcceptedIterate(obj)
  for (tries in seq_len(control$n.restart + 1L)) {
    ## reason: the Laplace approximation returns NaN wherever the inner
    ## Newton fails.
    opt <- tryCatch(
      suppressWarnings(
        nlminb(par, obj$fn, track$gr, lower = built$lower,
               upper = built$upper, control = ctl)),
      ## reason: the one error `nlminb` raises when R refuses to hand it
      ## a non-finite gradient is this boundary, and it ends the attempt
      ## rather than the fit. Any other error is a defect in the
      ## objective and is re-raised, because a fit returned from one
      ## would carry its own cause in `convergence$message` and read as
      ## a boundary stop that never happened.
      error = function(e) {
        if (!grepl("NA/NaN gradient evaluation", conditionMessage(e),
                   fixed = TRUE)) {
          stop(e)
        }
        tally$raised <- tally$raised + 1L
        list(objective = NA_real_, par = par, convergence = 1L,
             iterations = NA_integer_, message = conditionMessage(e))
      })
    if (!is.finite(opt$objective)) barren <- barren + 1L
    trace <- c(trace, opt$objective)
    ## Keep the best, never the last. Only an attempt `nlminb` returned
    ## from is ranked: its objective is the value at the point it
    ## returned, while a stop has no such point, and this objective is
    ## unbounded below at the boundary so anything less certain than a
    ## returned optimum would systematically outrank one.
    if (is.finite(opt$objective) &&
        (is.null(best) || opt$objective < best$objective)) {
      best <- opt
    }
    ## After a stop, carry on from the last point whose gradient could be
    ## evaluated, which is one the optimizer accepted, rather than from
    ## the initial values again.
    par <- if (is.finite(opt$objective)) {
      opt$par
    } else if (!is.null(track$state$par)) {
      track$state$par
    } else {
      par
    }
  }
  if (is.null(best)) {
    ## Named by what actually happened, because the two causes call for
    ## different things from the reader and an attempt that raised did
    ## not return an objective at all.
    n.try <- length(trace)
    cli::cli_abort(c(
      "No optimizer attempt out of {.val {n.try}} reached a usable
       point.",
      i = "Objectives seen: {.val {signif(trace, 6)}}, with {.val {NA}}
           where the attempt stopped before improving on its start.",
      if (tally$raised > 0L) {
        c(i = "{tally$raised} of them stopped on a gradient that could
               not be evaluated, which is the positive-definite boundary
               rather than a flat objective.")
      },
      i = "The Laplace approximation fails this way when the inner Hessian
           is singular. Try a smaller {.arg n.basis}, or a narrower
           {.arg sd.bound} in {.fn sternaControl}."
    ))
  }
  best$tries <- length(trace)
  best$trace <- trace
  best$attempts.failed <- barren
  best$attempts.raised <- tally$raised
  ## Reported, not used as a convergence test. See sternaControl(). Taken
  ## from the raw objective, so it is the true gradient at the reported
  ## point, and it is not finite when that point is one the optimizer
  ## stopped at because the gradient there could not be evaluated.
  best$gradient.norm <- max(abs(obj$gr(best$par)))
  best
}

#' Tell a steep marginal objective from a discontinuous one
#'
#' The Laplace objective is only as smooth as the inner mode is unique,
#' and for this model it is not always unique. A clone whose handful of
#' observations fit one component about as well as another has two
#' conditional modes, and an infinitesimal change in a shared parameter
#' flips which one the inner Newton finds. The objective then steps.
#'
#' @param obj An `RTMB` objective with random effects.
#' @param par Fitted fixed-effect vector.
#' @param eps Size of the smaller probe step.
#' The gradient at `par` may itself fail to evaluate, which is the case
#' this is called in most often, so it is handled rather than assumed
#' away. `TMB` does not return a partly bad gradient: its `gr` wraps the
#' inner solve in `try()` and turns a failure into `rep(NaN, length(x))`,
#' every component. `which.max()` of that is `integer(0)`, so indexing
#' with it gives `numeric(0)` and the comparison below used to raise
#' "argument is of length zero". There is then no steepest direction to
#' probe along and no parameter to name, which is reported as such.
#'
#' @return A list with the `jump` at `eps`, the `ratio` of the change at
#'   `10 * eps` to the change at `eps`, the `index` probed and whether
#'   the probes were `finite`. When the gradient at `par` cannot be
#'   evaluated, `index` and `parameter` are `NA` and `gradient` is
#'   `FALSE`.
#' @keywords internal
.sternaStepTest <- function(obj, par, eps = 1e-7) {
  g <- as.vector(obj$gr(par))
  if (!any(is.finite(g))) {
    ## Same outcome as a non-finite probe, because it is the same fact
    ## about the objective, reached one step earlier.
    return(list(jump = Inf, ratio = 1, index = NA_integer_,
                parameter = NA_character_, finite = FALSE,
                gradient = FALSE))
  }
  ## No masking of the remaining non-finite components is needed, because
  ## `which.max()` drops them: `which.max(abs(c(NaN, 3)))` is 2. Masking
  ## them to zero changes nothing, which a mutation of this line
  ## confirmed, so the line is not here.
  j <- which.max(abs(g))
  dir <- if (g[j] > 0) -1 else 1
  v0 <- obj$fn(par)
  p1 <- par; p1[j] <- p1[j] + dir * eps
  p2 <- par; p2[j] <- p2[j] + dir * eps * 10
  ## as.numeric() because the Laplace objective returns its value carrying
  ## the `logarithm` attribute from the determinant inside it, and `abs()`
  ## keeps attributes. The non-finite branch below assigns a bare `Inf` and
  ## so strips it, which made `jump` an attributed number exactly when the
  ## probe was finite and a bare one when it was not.
  d1 <- as.numeric(abs(obj$fn(p1) - v0))
  d2 <- as.numeric(abs(obj$fn(p2) - v0))
  ## Leave the inner warm start where the fit left it.
  obj$fn(par)
  finite <- is.finite(d1) && is.finite(d2)
  if (!is.finite(d1)) d1 <- Inf
  if (!is.finite(d2)) d2 <- Inf
  list(jump = d1,
       ratio = if (d1 > 0 && is.finite(d1)) d2 / d1 else 1,
       index = j, parameter = names(par)[j], finite = finite,
       gradient = TRUE)
}

#' Simplex weights from softmax parameters
#'
#' @param eta A clone by `K - 1` matrix, ignored when `K` is 1.
#' @param K Number of components.
#' @return A clone by `K` matrix with rows summing to 1.
#' @keywords internal
.softmaxWeights <- function(eta, K) {
  n <- nrow(eta)
  if (K == 1L) return(matrix(1, nrow = n, ncol = 1L))
  ex <- cbind(exp(eta[, seq_len(K - 1L), drop = FALSE]), 1)
  ex / rowSums(ex)
}

#' Fit the sterna engine
#'
#' @inheritParams .sternaADFun
#' @return A [SternaFit-class].
#' @keywords internal
.fitSterna <- function(x, K, lambda, seed, control) {
  built <- .sternaADFun(x, K, lambda, seed, control, random = TRUE)
  obj <- built$obj
  K <- built$K

  opt <- .sternaOptimize(built, control)
  gnorm <- opt$gradient.norm
  step <- .sternaStepTest(obj, opt$par)

  ## The random effects come back at their conditional modes,
  pl <- obj$env$parList(opt$par, obj$env$last.par.best)
  cond <- .cloneConditioning(obj, obj$env$last.par.best, pl, K, rownames(x))

  if (.gradAlarm(gnorm, control$grad.tol)) {
    if (cond$n.bad > 0L) {
      ## The clone named and the eigenvalue quoted have to be the same clone.
      nm <- names(cond$bad)
      show <- nm[seq_len(min(5L, length(nm)))]
      extra <- length(nm) - length(show)
      more <- if (extra > 0L) paste0(", and ", extra, " more") else ""
      wname <- names(cond$min.eig)[cond$worst]
      weig <- signif(cond$min.eig[[cond$worst]], 3)
      wscore <- signif(cond$score[[cond$worst]], 3)
      cli::cli_warn(c(
        "The Laplace approximation is undefined for {cond$n.bad}
         clone{?s} in this cohort.",
        x = "{.val {show}}{more}.",
        x = "The worst block, {.val {wname}}, keeps {.val {wscore}} of the
             prior curvature that holds it positive definite, with
             smallest eigenvalue {.val {weig}}.",
        i = "The marginal objective sums a log determinant over clones, so
             one block that is not positive definite makes it undefined
             for every clone. The reported gradient of
             {.val {signif(gnorm, 3)}} is a finite difference across that
             discontinuity, not a distance from a solution.",
        i = "Trajectories and amplitudes for the other clones are
             unaffected. The prior widths, the dispersion and every
             standard error should not be quoted from this fit.",
        i = "These clones have weights their own observations cannot
             identify, but they are not the cause. The objective carries
             {.code +0.5 * log det H} and so is unbounded below at the
             boundary of the positive-definite cone, one boundary per
             clone, and this fit is part way down one of them. Refitting
             from a different {.arg seed}, or a smaller {.arg n.basis},
             is what recovers it. Dropping the clones named above also
             works, by re-optimizing rather than by removing a defect:
             dropping ten random clones instead leaves the fit broken.
             Narrowing {.arg sd.bound} in {.fn sternaControl} hides it by
             pinning the prior width that is already the only reason most
             blocks are positive definite."
      ))
    } else if (!step$gradient) {
      ## Before the branch below, which names the parameter it probed
      ## along. There is none here: the gradient at the reported point
      ## could not be evaluated, so there was no direction to probe.
      cli::cli_warn(c(
        "The marginal gradient cannot be evaluated at the fitted point.",
        x = "The inner Newton fails there, so {.fn nlminb} stopped rather
             than returning, and this is the last point it accepted.",
        i = "Every per-clone block has to be positive definite for the
             marginal to exist, and at least one is not. The weights and
             amplitudes are still each clone's own conditional modes. The
             basis, the prior widths and the dispersion should not be
             quoted from this fit.",
        i = "Refitting from a different {.arg seed}, or a smaller
             {.arg n.basis}, is what recovers it."
      ))
    } else if (!step$finite) {
      cli::cli_warn(c(
        "The marginal objective is not finite next to the fitted point.",
        x = "Moving {.field {step$parameter}} by {.val {1e-07}} makes it
             {.val {NaN}}, so the reported gradient of
             {.val {signif(gnorm, 3)}} is a difference across that edge.",
        i = "No single clone accounts for it: the worst block still keeps
             {.val {signif(min(cond$score), 3)}} of its prior curvature,
             against a threshold of {.val {cond$tol}}.",
        i = "The inner solve is failing somewhere this diagnostic cannot
             localize. Try a smaller {.arg n.basis}, another {.arg seed},
             or a narrower {.arg sd.bound} in {.fn sternaControl}."
      ))
    } else if (isTRUE(step$jump > 0.01) && isTRUE(step$ratio < 3)) {
      cli::cli_warn(c(
        "The marginal objective steps at the fitted point.",
        x = "Moving {.field {step$parameter}} by {.val {1e-07}} changes it
             by {.val {signif(step$jump, 3)}}, and a step ten times
             larger changes it by only {.val {signif(step$ratio, 3)}}
             times as much.",
        i = "Some clone's conditional posterior has two modes, so the
             Laplace approximation is discontinuous here. The reported
             gradient of {.val {signif(gnorm, 3)}} measures that step, not
             a failure to converge.",
        i = "Trajectories and amplitudes are usually still sound. The
             prior widths and the dispersion should not be quoted from
             this fit. Narrowing {.arg sd.bound} in {.fn sternaControl}
             makes the clone posteriors unimodal and is the first thing to
             try."
      ))
    } else {
      cli::cli_warn(c(
        "The fit stopped where the objective is still changing.",
        x = "Largest gradient component {.val {signif(gnorm, 3)}}, against
             {.val {control$grad.tol}}.",
        i = "{.val {opt$message}}",
        i = "Raise {.arg n.restart} or {.arg max.iter} in
             {.fn sternaControl}, or try another {.arg seed}."
      ))
    }
  }

  if (control$sdreport && cond$n.bad > 0L) {
    ## The clone named and the eigenvalue quoted have to be the same clone.
    bname <- names(cond$min.eig)[cond$bad[1L]]
    cli::cli_abort(c(
      "Standard errors were requested, but the Laplace approximation is
       undefined for {cond$n.bad} clone{?s}.",
      x = "{.fn sdreport} inverts the inner Hessian, and {.val {bname}}
           contributes a block whose smallest eigenvalue is
           {.val {signif(cond$min.eig[[bname]], 3)}}.",
      i = "Every number it would return is a number this fit cannot
           support. Drop those clones, or fit with
           {.code sdreport = FALSE} and quote trajectories only."
    ))
  }
  sdr <- if (control$sdreport) RTMB::sdreport(obj, par.fixed = opt$par) else NULL

  beta <- .softmaxWeights(pl$eta, K)
  canon <- .canonicalizeFit(.centerRows(pl$log.gamma), beta,
                            exp(as.vector(pl$log.s)), built$spec,
                            control$grid.size)

  rn <- rownames(x)
  rownames(canon$beta) <- rn
  colnames(canon$beta) <- paste0("b", seq_len(K))
  rownames(canon$basis.par) <- paste0("b", seq_len(K))
  names(canon$scale) <- rn

  ## Read after canonicalization
  collapse <- .weightCollapse(canon$beta)
  .warnWeightCollapse(collapse, K)

  bb <- identical(control$likelihood, "beta-binomial")

  cfg <- c(list(engine = "sterna", n.basis = K, lambda = lambda,
                basis.spec = unclass(built$spec)), control)

  new("SternaFit",
      engine        = "sterna",
      methodVersion = .methodVersion(if (bb) "fit.sterna.bb" else "fit.sterna"),
      config        = cfg,
      basisSpec     = unclass(built$spec),
      basisPar      = canon$basis.par,
      beta          = canon$beta,
      scale         = canon$scale,
      dispersion    = exp(as.vector(pl$log.theta)),
      K             = K,
      timeMap       = list(peak = canon$peak, order = canon$order),
      convergence   = list(objective = opt$objective,
                           iterations = opt$iterations,
                           status = opt$convergence,
                           message = opt$message,
                           gradient.norm = gnorm,
                           tries = opt$tries,
                           trace = opt$trace,
                           attempts.failed = opt$attempts.failed,
                           attempts.raised = opt$attempts.raised,
                           step.test = step,
                           conditioning = cond,
                           collapse = collapse,
                           n.fixed = length(opt$par),
                           n.random = length(obj$env$random),
                           prior = list(eta.mu = as.vector(pl$eta.mu),
                                        eta.sd = exp(as.vector(pl$log.eta.sd)),
                                        s.mu = as.vector(pl$s.mu),
                                        s.sd = exp(as.vector(pl$log.s.sd)))),
      seed          = as.integer(seed),
      sdreport      = sdr,
      data          = x,
      provenance    = .provenance(match.call(), cfg, seed,
                                  list(n.clone = nrow(x),
                                       n.obs = built$dat$nObs)))
}
