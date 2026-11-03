#' @importFrom stats plogis qlogis qnorm
NULL

#' Recover the shared parameters a fit was computed at
#'
#' The fit is stored canonically: components ordered by peak time and each
#' one divided by its own peak, with the compensating factor pushed into
#' the weights and the amplitude. Both operations are invertible exactly,
#' which is why no extra copy of the parameters has to be carried.
#'
#' Dividing component \eqn{k} by \eqn{c_k} subtracts \eqn{\log c_k} from
#' every coefficient in row \eqn{k}, and the engine's own
#' `.centerRows()` fixes each row's mean at zero, so re-centering the
#' stored coefficients returns the fitted ones exactly. The ordering is
#' stored in `timeMap$order`, and the prior hyperparameters are stored in
#' `convergence$prior`, both in the engine's own coordinates.
#'
#' @param x A [SternaFit-class] from the `sterna` engine.
#' @return A list in the layout `.cloneLaplaceState()` expects.
#' @keywords internal
.fitPsi <- function(x) {
  if (!identical(x@engine, "sterna")) {
    cli::cli_abort(c(
      "Intervals are only available for the {.val sterna} engine.",
      i = "The published method reports point estimates and has no
           uncertainty to report."
    ))
  }
  if (identical(x@config$likelihood, "beta-binomial")) {
    cli::cli_abort(c(
      "Intervals are not implemented for the beta-binomial likelihood.",
      x = "The conditional score and information below are the negative
           binomial's, and using them on a beta-binomial fit would give a
           number computed from the wrong model.",
      i = "Refit with {.code likelihood = \"nbinom\"} for intervals, or
           read the point estimates, which are the fit's own."
    ))
  }
  if (is.null(x@data)) {
    cli::cli_abort("{.arg x} carries no data, so nothing can be recomputed.")
  }
  ord <- as.integer(x@timeMap$order)
  if (length(ord) != x@K || !setequal(ord, seq_len(x@K))) {
    cli::cli_abort("The stored component ordering is not a permutation of
                    {.val {x@K}} components.")
  }
  pr <- x@convergence$prior
  need <- c("eta.mu", "eta.sd", "s.mu", "s.sd")
  if (!all(need %in% names(pr))) {
    cli::cli_abort(c(
      "This fit does not carry its prior hyperparameters.",
      i = "Refit; they are needed to recompute a conditional covariance."
    ))
  }
  ## order() of a permutation is its inverse, so canonical row inv[k] is
  ## fitted row k.
  inv <- order(ord)
  list(
    log.gamma  = x@basisPar[inv, , drop = FALSE],
    eta.mu     = pr$eta.mu,
    log.eta.sd = log(pr$eta.sd),
    s.mu       = pr$s.mu,
    log.s.sd   = log(pr$s.sd),
    log.theta  = log(x@dispersion)
  )
}

#' Invert a stack of small positive-definite matrices
#'
#' One `K` by `K` matrix per clone. Done as `K` back-substitutions over
#' the whole stack rather than one `solve()` per clone, which is the same
#' arithmetic with the loop on the short axis.
#'
#' @param A A `nC` by `K` by `K` array, every slice positive definite.
#' @return An array of the same shape holding the inverses.
#' @keywords internal
.invStack <- function(A) {
  nC <- dim(A)[1L]
  K <- dim(A)[2L]
  L <- .cholStack(A, strict = FALSE)
  ok <- .cholOK(L)
  if (!all(ok)) {
    cli::cli_abort(c(
      "{sum(!ok)} of {nC} expected-information blocks will not factor.",
      x = "First at clone index {.val {which(!ok)[1L]}}.",
      i = "`J'WJ + P` is positive definite by construction, so this is a
           defect rather than a difficult clone."
    ))
  }
  U <- array(0, c(nC, K, K))
  for (k in seq_len(K)) {
    e <- numeric(K)
    e[k] <- 1
    U[, , k] <- .backSolveTStack(L, e)
  }
  ## U holds the columns of L^-T, and (L L')^-1 = L^-T L^-1 = U U'.
  S <- array(0, c(nC, K, K))
  for (m in seq_len(K)) {
    for (n in seq_len(m)) {
      ## matrix(), not drop = TRUE: at one component the slice is a
      ## vector and rowSums() would refuse it.
      s <- rowSums(matrix(U[, m, ], nC, K) * matrix(U[, n, ], nC, K))
      S[, m, n] <- s
      S[, n, m] <- s
    }
  }
  S
}

#' Per-clone conditional covariance of the random effects
#'
#' @param x A [SternaFit-class].
#' @param tol How far the recomputed conditional modes may sit from the
#'   stored ones before the fit is refused.
#' @return A list with the fitted weights `p` (clones by `K`), the
#'   covariance stack `sigma` (clones by `K` by `K`, in the engine's
#'   coordinates `(eta_1..eta_{K-1}, log s)`), and the component order.
#' @keywords internal
.cloneConditionalCov <- function(x, tol = 1e-3) {
  psi <- .fitPsi(x)
  K <- x@K
  km <- seq_len(K - 1L)
  spec <- structure(x@basisSpec, class = "sternaBasisSpec")
  dat <- .sternaData(x@data, spec, x@config$lambda)
  beta <- x@beta
  nC <- nrow(beta)
  ord <- as.integer(x@timeMap$order)
  inv <- order(ord)
  grid <- seq(spec$raw.range[1L], spec$raw.range[2L],
              length.out = as.integer(x@config$grid.size))
  cvec <- apply(.evalBasis(spec, .centerRows(psi$log.gamma), grid), 2L, max)
  if (any(!is.finite(cvec)) || any(cvec <= 0)) {
    cli::cli_abort("{sum(!is.finite(cvec) | cvec <= 0)} component{?s}
                    ha{?s/ve} a non-positive peak, so the canonical form
                    cannot be inverted.")
  }

  r <- beta[, inv, drop = FALSE] / rep(cvec, each = nC)
  tot <- rowSums(r)
  if (any(!is.finite(tot)) || any(tot <= 0)) {
    cli::cli_abort("{sum(!is.finite(tot) | tot <= 0)} clone{?s} ha{?s/ve}
                    weights that cannot be mapped back to the fitted
                    parameterization.")
  }
  lam <- 1 / tot
  pfit <- r * lam
  ## A weight that underflowed to zero has no finite logit, so the fitted
  ## point is not recoverable for that clone and saying so beats a guess.
  if (K > 1L && any(pfit <= 0)) {
    bad <- which(apply(pfit <= 0, 1L, any))
    cli::cli_abort(c(
      "{length(bad)} clone{?s} ha{?s/ve} a weight of exactly zero.",
      x = "First at {.val {rownames(beta)[bad[1L]]}}.",
      i = "A zero weight has no finite logit, so there is no point to
           expand around. Refit at a smaller {.arg n.basis}."
    ))
  }
  v <- matrix(0, nC, K)
  if (K > 1L) {
    v[, km] <- log(pfit[, km, drop = FALSE]) - log(pfit[, K])
  }
  v[, K] <- log(as.vector(x@scale)) - log(lam)

  ## Assemble score and information AT that point, as a matched pair.
  theta <- exp(as.numeric(psi$log.theta))
  s.sd <- exp(as.numeric(psi$log.s.sd))
  eta.sd <- exp(as.numeric(psi$log.eta.sd))
  bmat <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
  prec <- c(rep(1 / eta.sd^2, max(K - 1L, 0L)), 1 / s.sd^2)
  pmean <- c(as.numeric(psi$eta.mu)[km], as.numeric(psi$s.mu))
  info <- .cloneInfo(dat, bmat, dat$clone, dat$sample, dat$count, theta,
                     prec, pmean, K, v)

  La <- .cholStack(info$A)
  step <- .backSolveTStack(La, .forwardSolveStack(La, info$gr))
  ## reason: at one component there is no weight block, so `step` can
  ## be empty and `max()` then returns -Inf with a warning. The
  ## non-finite branch immediately below is what handles it.
  worst <- suppressWarnings(max(abs(step)))
  if (!is.finite(worst) || worst > tol) {
    i.bad <- if (all(is.finite(step))) {
      which.max(apply(abs(step), 1L, max))
    } else {
      which(apply(!is.finite(step), 1L, any))[1L]
    }
    cli::cli_abort(c(
      "The estimates this fit reports are not conditional modes.",
      x = "The largest Newton step from them is
           {.val {signif(worst, 3)}}, worst at clone
           {.val {rownames(beta)[i.bad]}}.",
      i = "The optimizer reported status {.val {x@convergence$status}}
           with a gradient of
           {.val {signif(x@convergence$gradient.norm, 3)}}.",
      i = "A conditional covariance is the curvature at a mode, so there
           is nothing here to report. Refit, or read the point estimates
           only."
    ))
  }

  list(p = pfit, sigma = .invStack(info$A), order = ord,
       v = v, newton.step = worst)
}

#' Delta-method variance of softmax weights
#'
#' With \eqn{\beta = \mathrm{softmax}(\eta, 0)} the Jacobian is
#' \eqn{\partial \beta_k / \partial \eta_j = \beta_k(\delta_{kj} -
#' \beta_j)} for \eqn{j = 1,\dots,K-1}, so
#' \eqn{\mathrm{Var}(\beta_k) \approx [J \Sigma J']_{kk}}. Only the
#' diagonal is wanted, so the sum is taken over the two \eqn{\eta}
#' indices directly and \eqn{J} is never formed.
#'
#' Separate from its caller so that it can be checked against
#' `numDeriv::jacobian()` on the map itself, and against Monte Carlo in the
#' small-variance limit where the delta method is exact.
#'
#' @param p Weights, clones by `K`, each row on the simplex.
#' @param sigma Covariance of `eta`, clones by `K-1` by `K-1`.
#' @return A clones by `K` matrix of variances.
#' @keywords internal
.deltaSoftmaxVar <- function(p, sigma) {
  K <- ncol(p)
  if (K == 1L) return(matrix(0, nrow(p), 1L))
  km <- seq_len(K - 1L)
  if (!identical(dim(sigma), c(nrow(p), K - 1L, K - 1L))) {
    cli::cli_abort("{.arg sigma} must be {.val {nrow(p)}} by {.val {K - 1L}}
                    by {.val {K - 1L}}.")
  }
  out <- matrix(0, nrow(p), K)
  for (a in km) {
    for (b in km) {
      sab <- sigma[, a, b]
      for (k in seq_len(K)) {
        out[, k] <- out[, k] +
          p[, k] * ((k == a) - p[, a]) *
          p[, k] * ((k == b) - p[, b]) * sab
      }
    }
  }
  out
}

#' Variance of a linear combination, one per clone
#'
#' @param g Gradients, clones by `K`.
#' @param sigma Covariance, clones by `K` by `K`.
#' @return A numeric vector, one per clone.
#' @keywords internal
.deltaQuadForm <- function(g, sigma) {
  K <- ncol(g)
  out <- numeric(nrow(g))
  for (a in seq_len(K)) {
    for (b in seq_len(K)) {
      out <- out + g[, a] * g[, b] * sigma[, a, b]
    }
  }
  out
}

#' Conditional intervals for the per-clone weights and amplitude
#'
#' @section What the interval is:
#' The conditional covariance of clone \eqn{i}'s random effects given the
#' shared parameters, propagated to the reported scale. Write
#' \eqn{v_i = (\eta_{i1},\dots,\eta_{i,K-1}, \log s_i)} and
#' \eqn{A_i = J_i' W_i J_i + P} for the expected information, with
#' \eqn{W} the negative binomial weight
#' \eqn{\theta\mu/(\theta+\mu)} and \eqn{P} the prior precision. Then
#' \eqn{\mathrm{Var}(v_i) \approx A_i^{-1}}.
#'
#' @param x A [SternaFit-class].
#' @param level Interval level.
#' @return A list of matrices: `se`, `lower` and `upper` for the weights,
#'   and `scale.se`, `scale.lower`, `scale.upper` for the amplitude.
#' @keywords internal
.cloneWeightIntervals <- function(x, level = 0.95) {
  if (length(level) != 1L || !is.numeric(level) || !is.finite(level) ||
      level <= 0 || level >= 1) {
    cli::cli_abort("{.arg level} must be one number strictly between 0 and 1,
                    not {.val {level}}.")
  }
  K <- x@K
  beta <- x@beta
  nC <- nrow(beta)
  z <- stats::qnorm(1 - (1 - level) / 2)

  cv <- .cloneConditionalCov(x)
  sigma <- cv$sigma
  ord <- cv$order
  inv <- order(ord)
  p <- cv$p

  if (K == 1L) {
    se <- matrix(0, nC, 1L, dimnames = dimnames(beta))
    lo <- up <- matrix(1, nC, 1L, dimnames = dimnames(beta))
    g2 <- sigma[, 1L, 1L]
  } else {
    km <- seq_len(K - 1L)
    v.fit <- .deltaSoftmaxVar(beta[, inv, drop = FALSE],
                              sigma[, km, km, drop = FALSE])
    v <- v.fit[, ord, drop = FALSE]
    se <- sqrt(pmax(v, 0))

    ## The interval on the logit scale.
    bb <- pmin(pmax(beta, .Machine$double.eps), 1 - .Machine$double.eps)
    se.l <- se / (bb * (1 - bb))
    lo <- stats::plogis(stats::qlogis(bb) - z * se.l)
    up <- stats::plogis(stats::qlogis(bb) + z * se.l)
    dimnames(se) <- dimnames(lo) <- dimnames(up) <- dimnames(beta)

    g <- cbind(beta[, inv, drop = FALSE][, km, drop = FALSE] -
                 p[, km, drop = FALSE], 1)
    g2 <- .deltaQuadForm(g, sigma)
  }

  s.se <- sqrt(pmax(g2, 0))
  s <- as.vector(x@scale)
  list(
    se = se, lower = lo, upper = up,
    ## On the log scale, so the bound is positive whatever the width.
    scale.se = s * s.se,
    scale.lower = s * exp(-z * s.se),
    scale.upper = s * exp(z * s.se)
  )
}
