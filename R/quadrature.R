#' @importFrom stats pnbinom
NULL

#' Gauss-Hermite nodes and weights
#'
#' For the weight \eqn{e^{-x^2}}, so that
#' \eqn{\int e^{-x^2} f(x)\,dx \approx \sum_m w_m f(x_m)} and
#' \eqn{\sum_m w_m = \sqrt{\pi}}. Built by the Golub-Welsch algorithm: the
#' nodes are the eigenvalues of the symmetric tridiagonal Jacobi matrix of the
#' recurrence, with zero diagonal and off-diagonal \eqn{\sqrt{n/2}}, and the
#' weights are \eqn{\sqrt{\pi}} times the squared first component of each
#' eigenvector.
#'
#' @param n Number of nodes, at least 1.
#' @return A list with the nodes `x` in increasing order and the weights
#'   `w`.
#' @keywords internal
.gaussHermite <- function(n) {
  n <- .oneCount(n, "n")
  if (n < 1L) {
    cli::cli_abort("{.arg n} must be at least 1, not {.val {n}}.")
  }
  if (n == 1L) return(list(x = 0, w = sqrt(pi)))
  b <- sqrt(seq_len(n - 1L) / 2)
  J <- matrix(0, n, n)
  J[cbind(seq_len(n - 1L), 2:n)] <- b
  J[cbind(2:n, seq_len(n - 1L))] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = sqrt(pi) * e$vectors[1L, o]^2)
}

#' Per-clone marginal likelihood on prior-placed weight nodes
#'
#' The integral [selectK()] scores a held-out clone with, evaluated by
#' quadrature rather than by the Laplace approximation the engine uses to fit:
#' \deqn{p(y_i \mid \psi) = \int \prod_c f(y_{ic} \mid \mu_{ic})\,
#'   \prod_k \phi(\eta_{ik}; \eta_\mu, \eta_\sigma)\,
#'   \phi(u_i; s_\mu, s_\sigma)\, d\eta_i\, du_i}
#' with \eqn{u_i = \log s_i} and
#' \eqn{\log \mu_{ic} = \log n_c + u_i +
#'   \log\sum_k e^{\eta_{ik}} b_k(t_c) - \log\sum_k e^{\eta_{ik}}}.
#'
#' @section How the nodes are placed:
#' The \eqn{\eta} dimensions use nodes on the prior, which absorbs the prior
#' density into the weights. The \eqn{u} dimension does not: its likelihood is
#' far narrower than its prior, measured at a conditional standard deviation of
#' 0.11 on a cohort of low counts and 0.02 at a depth of 3e4, against a prior
#' one of 1.72. Prior-placed nodes therefore under-resolve the peak by a
#' factor of fifteen to eighty and need thousands of them. Instead \eqn{u} is
#' centered by three Newton steps on its own conditional mode and scaled by the
#' conditional curvature, with the \eqn{e^{z^2}} correction that an adaptive
#' rule requires. Dropping that correction moves the answer by 2.08 nats on
#' six clones, which a guard test measures.
#'
#' Censored cells enter the integrand exactly, through the negative binomial
#' lower tail. They enter the Newton centering as the zeros they are, which
#' affects how well the nodes are placed and not what is being integrated.
#'
#' @param dat Output of [.sternaData()].
#' @param psi Shared parameters: `log.gamma`, `log.theta`, `eta.mu`,
#'   `log.eta.sd`, `s.mu`, `log.s.sd`.
#' @param K Number of components.
#' @param n.node Nodes per dimension. The grid is `n.node^K`, so cost is
#'   exponential in `K`. See the cost section.
#' @return A numeric vector of `-log p(y_i | psi)`, one per clone of
#'   `dat`, in clone order.
#' @keywords internal
.cloneMarginalPrior <- function(dat, psi, K, n.node) {
  K <- as.integer(K)
  n.node <- .oneCount(n.node, "n.node")
  if (n.node < 1L) {
    cli::cli_abort("{.arg n.node} must be at least 1, not {.val {n.node}}.")
  }
  theta <- exp(as.numeric(psi$log.theta))
  s.mu <- as.numeric(psi$s.mu)
  s.sd <- exp(as.numeric(psi$log.s.sd))
  bmat <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
  cl <- dat$clone
  nC <- dat$nClone
  gh <- .gaussHermite(n.node)

  if (K > 1L) {
    eta.mu <- as.numeric(psi$eta.mu)[seq_len(K - 1L)]
    eta.sd <- exp(as.numeric(psi$log.eta.sd))
    idx <- as.matrix(expand.grid(rep(list(seq_len(n.node)), K - 1L)))
    ## The prior is absorbed into the weights by the substitution
    ## eta = mu + sqrt(2) sd z, which leaves w / sqrt(pi) per dimension.
    lw.eta <- rowSums(matrix(log(gh$w)[idx], nrow = nrow(idx))) -
      (K - 1L) * 0.5 * log(pi)
  } else {
    idx <- matrix(0L, 1L, 0L)
    lw.eta <- 0
  }

  ## A clone never seen cannot have an amplitude, and the moment start
  ## below would be -Inf for it.
  tot <- as.vector(rowsum(dat$count, cl, reorder = TRUE))
  if (any(tot <= 0)) {
    cli::cli_abort(c(
      "{sum(tot <= 0)} clone{?s} ha{?s/ve} no positive count anywhere.",
      x = "For example clone {.val {which(tot <= 0)[1L]}}.",
      i = "Amplitude is unidentified for a clone that was never seen.
           Raise {.arg min.timepoints} in {.fn combineTrajectories}."
    ))
  }

  first <- TRUE
  acc.max <- rep(-Inf, nC)
  acc.sum <- rep(0, nC)
  cnt <- dat$count
  for (g in seq_len(nrow(idx))) {
    ex <- if (K > 1L) {
      c(exp(eta.mu + sqrt(2) * eta.sd * gh$x[idx[g, ]]), 1)
    } else 1
    ## log h(t), the shape at this eta node, one value per sample.
    lh <- log(as.vector(bmat %*% ex)) - log(sum(ex))
    cj <- dat$log.depth + lh[dat$sample]
    ecj <- exp(cj)

    ## Conditional mode and curvature of u, from the moment estimator
    ## then Newton. Vectorized over clones, so the whole cohort is
    ## centered at once.
    agg <- rowsum(cbind(cnt, ecj), cl, reorder = TRUE)
    u <- unname(log(agg[, 1L]) - log(agg[, 2L]))
    for (it in seq_len(3L)) {
      mu <- exp(u[cl] + cj)
      gr <- as.vector(rowsum(cnt - (cnt + theta) * mu / (theta + mu), cl,
                             reorder = TRUE)) - (u - s.mu) / s.sd^2
      he <- as.vector(rowsum((cnt + theta) * theta * mu / (theta + mu)^2,
                             cl, reorder = TRUE)) + 1 / s.sd^2
      u <- u + pmax(pmin(gr / he, 2), -2)
    }
    mu <- exp(u[cl] + cj)
    he <- as.vector(rowsum((cnt + theta) * theta * mu / (theta + mu)^2,
                           cl, reorder = TRUE)) + 1 / s.sd^2
    tau <- 1 / sqrt(he)
    ljac <- log(sqrt(2) * tau)

    for (m in seq_len(n.node)) {
      uu <- u + sqrt(2) * tau * gh$x[m]
      lmu <- uu[cl] + cj
      ll <- numeric(dat$nObs)
      if (length(dat$obs)) {
        ll[dat$obs] <- .dnbinomLog(cnt[dat$obs], lmu[dat$obs], theta,
                                   dat$lgy1)
      }
      if (length(dat$cens)) {
        ll[dat$cens] <- stats::pnbinom(dat$cens.q, size = theta,
                                       mu = exp(lmu[dat$cens]),
                                       log.p = TRUE)
      }
      lv <- as.vector(rowsum(ll, cl, reorder = TRUE)) +
        stats::dnorm(uu, s.mu, s.sd, log = TRUE) + ljac +
        log(gh$w[m]) + gh$x[m]^2 + lw.eta[g]
      if (first) {
        acc.max <- lv
        acc.sum <- rep(1, nC)
        first <- FALSE
      } else {
        nm <- pmax(acc.max, lv)
        acc.sum <- acc.sum * exp(acc.max - nm) + exp(lv - nm)
        acc.max <- nm
      }
    }
  }
  out <- -(acc.max + log(acc.sum))
  if (any(!is.finite(out))) {
    cli::cli_abort(c(
      "{sum(!is.finite(out))} clone{?s} gave a non-finite marginal.",
      x = "At {.val {K}} component{?s} with {.val {n.node}} node{?s} per
           dimension.",
      i = "Every term in the grid underflowed, which means the shared
           parameters put the clone's observations outside the range the
           prior can reach. {.fn selectK} reports this as a group it could
           not score."
    ))
  }
  out
}

#' The Laplace version of the held-out score
#'
#' Not used. [selectK()] scores by quadrature because this does not work, and a
#' test asserts that the two still disagree by more than the quantity being
#' measured. If a future change makes them agree, either the quadrature stopped
#' being exact or the engine's inner solve changed, and both should break
#' loudly rather than quietly restore a score whose comparison across `K` had
#' the wrong sign.
#'
#' @inheritParams .cloneMarginal
#' @param x The held-out clones.
#' @param control Output of [sternaControl()].
#' @param spec Shared basis.
#' @return `-2` times the Laplace predictive log density, summed.
#' @keywords internal
.sternaPredictiveLaplaceProbe <- function(x, K, psi, control, spec) {
  dat <- .sternaData(x, spec, 0)
  init <- .sternaInit(dat, K, control)
  for (nm in names(psi)) init[[nm]] <- psi[[nm]]
  P <- control$spline.dim
  map <- list(log.gamma = factor(rep(NA_integer_, K * P)),
              log.theta = factor(NA_integer_),
              eta.mu = factor(rep(NA_integer_, max(K - 1L, 1L))),
              log.eta.sd = factor(NA_integer_), s.mu = factor(NA_integer_),
              log.s.sd = factor(NA_integer_))
  if (K == 1L) map$eta <- factor(rep(NA_integer_, length(init$eta)))
  obj <- RTMB::MakeADFun(.sternaNll(dat, K), init, map = map,
                         random = c("log.s", if (K > 1L) "eta"),
                         silent = TRUE)
  ## reason: the inner Newton returns NaN rather than signaling when a
  ## clone's block is not positive definite, which is the pathology this
  ## probe exists to document.
  2 * suppressWarnings(as.numeric(obj$fn()))
}
