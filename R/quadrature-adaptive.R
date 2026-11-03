#' Lower Cholesky factor of a stack of small matrices
#'
#' Cholesky-Banachiewicz, with the recursion over the matrix indices and
#' every arithmetic step over the stack. Returns `L` with
#' `A[i, , ] == L[i, , ] %*% t(L[i, , ])`.
#'
#' `strict = FALSE` leaves `NaN` in any row that is not positive
#' definite rather than failing, so the caller can substitute a matrix
#' that is. That is how the map is built: from the observed Hessian where
#' it factors, which is almost everywhere, and from the expected
#' information where it does not.
#'
#' @param A A `n` by `K` by `K` array of symmetric matrices.
#' @param strict Fail on a row that is not positive definite, rather than
#'   returning `NaN` for it.
#' @return An array of the same shape, lower triangular in the last two
#'   indices.
#' @keywords internal
.cholStack <- function(A, strict = TRUE) {
  K <- dim(A)[2L]
  L <- array(0, dim(A))
  for (j in seq_len(K)) {
    s <- A[, j, j]
    for (k in seq_len(j - 1L)) s <- s - L[, j, k]^2
    bad <- !is.finite(s) | s <= 0
    if (strict && any(bad)) {
      cli::cli_abort(c(
        "A clone's curvature is not positive definite at pivot
         {.val {j}}.",
        x = "{sum(bad)} of {.val {dim(A)[1L]}} clone{?s}.",
        i = "The matrix factored strictly is the expected information,
             which is a non-negative definite term plus a strictly
             positive prior precision, so this cannot happen from the
             model. It means the assembly changed."
      ))
    }
    s[bad] <- NaN
    L[, j, j] <- sqrt(s)
    for (m in seq_len(K - j) + j) {
      s <- A[, m, j]
      for (k in seq_len(j - 1L)) s <- s - L[, m, k] * L[, j, k]
      L[, m, j] <- s / L[, j, j]
    }
  }
  L
}

#' Which rows of a Cholesky stack came back usable
#'
#' @param L From [.cholStack()] with `strict = FALSE`.
#' @return A logical vector, one per row.
#' @keywords internal
.cholOK <- function(L) {
  K <- dim(L)[2L]
  ok <- rep(TRUE, dim(L)[1L])
  for (m in seq_len(K)) ok <- ok & is.finite(L[, m, m]) & L[, m, m] > 0
  ok
}

#' Solve `L z = b` over a stack, `L` lower triangular
#'
#' @param L From [.cholStack()].
#' @param b An `n` by `K` matrix.
#' @return An `n` by `K` matrix.
#' @keywords internal
.forwardSolveStack <- function(L, b) {
  K <- dim(L)[2L]
  z <- matrix(0, nrow(b), K)
  for (m in seq_len(K)) {
    s <- b[, m]
    for (k in seq_len(m - 1L)) s <- s - L[, m, k] * z[, k]
    z[, m] <- s / L[, m, m]
  }
  z
}

#' Solve `t(L) z = x` over a stack, `L` lower triangular
#'
#' This is the map. With `A = L L'`, the change of variables
#' \eqn{v = \hat{v} + \sqrt{2}\, L^{-\top} x} gives
#' \eqn{(v - \hat{v})' A (v - \hat{v}) = 2 |x|^2}, so the integrand's
#' curvature is the identity in `x` and a product Gauss-Hermite rule in
#' `x` is placed exactly where the mass is.
#'
#' `L^{-1}` in place of `L^{-\top}` is a different and legal change of
#' variables, converging more slowly rather than wrongly, and the two are
#' hard to tell apart by agreement with another integrator. The identity
#' above separates them with no integral at all, and a test asserts it.
#'
#' @param L From [.cholStack()].
#' @param x Either a length-`K` vector, shared across the stack, or an
#'   `n` by `K` matrix.
#' @return An `n` by `K` matrix.
#' @keywords internal
.backSolveTStack <- function(L, x) {
  K <- dim(L)[2L]
  n <- dim(L)[1L]
  if (is.matrix(x)) {
    if (!identical(dim(x), c(n, K))) {
      cli::cli_abort("{.arg x} must be {.val {n}} by {.val {K}}.")
    }
  } else {
    if (length(x) != K) {
      cli::cli_abort("{.arg x} must have length {.val {K}}.")
    }
    x <- matrix(x, nrow = n, ncol = K, byrow = TRUE)
  }
  z <- matrix(0, n, K)
  for (m in rev(seq_len(K))) {
    s <- x[, m]
    for (k in seq_len(K - m) + m) s <- s - L[, k, m] * z[, k]
    z[, m] <- s / L[, m, m]
  }
  z
}

#' Log expected counts and the derivatives of the shape in the weights
#'
#' One place for the softmax algebra, because it is written twice
#' otherwise and the second derivative is easy to get wrong. With
#' \eqn{p_k = e^{\eta_k} / \sum_l e^{\eta_l}} and \eqn{\eta_K = 0},
#' \eqn{h_c = \sum_k p_k b_k(t_c)} and \eqn{r_{ck} = b_k(t_c) / h_c},
#' \deqn{\partial \log h_c / \partial \eta_j = p_j (r_{cj} - 1),}
#' \deqn{\partial^2 \log h_c / \partial \eta_j \partial \eta_l =
#'   -p_j p_l (r_{cj} r_{cl} - 1) + \delta_{jl}\, p_j (r_{cj} - 1).}
#' The second is symmetric, which is the cheapest check that it is right:
#' the off-diagonal reduces to \eqn{-p_j p_l (r_j r_l - 1)}, which does
#' not depend on which index came first.
#'
#' @param bmat Sample by component basis values.
#' @param eta An `n` by `K - 1` matrix of weight logits, or a zero-column
#'   matrix at one component.
#' @param cl Clone index per observation.
#' @param sm Sample index per observation.
#' @return A list with `lh` the log shape per observation, `q` the first
#'   derivatives (observation by `K - 1`), and `hh` the second
#'   derivatives (observation by `K - 1` by `K - 1`).
#' @keywords internal
.shapeDerivs <- function(bmat, eta, cl, sm) {
  K <- ncol(bmat)
  nO <- length(cl)
  if (K == 1L) {
    return(list(lh = log(bmat[sm, 1L]),
                q = matrix(0, nO, 0L),
                hh = array(0, c(nO, 0L, 0L))))
  }
  ex <- cbind(exp(eta), 1)
  p <- ex / rowSums(ex)
  ## h per observation: the clone's weights against its sample's basis.
  h <- rowSums(p[cl, , drop = FALSE] * bmat[sm, , drop = FALSE])
  r <- bmat[sm, , drop = FALSE] / h
  pj <- p[cl, seq_len(K - 1L), drop = FALSE]
  rj <- r[, seq_len(K - 1L), drop = FALSE]
  q <- pj * (rj - 1)
  hh <- array(0, c(nO, K - 1L, K - 1L))
  for (j in seq_len(K - 1L)) {
    for (l in seq_len(K - 1L)) {
      v <- -pj[, j] * pj[, l] * (rj[, j] * rj[, l] - 1)
      if (j == l) v <- v + pj[, j] * (rj[, j] - 1)
      hh[, j, l] <- v
    }
  }
  list(lh = log(h), q = q, hh = hh)
}

#' Score and information of one clone's conditional, at a given point
#'
#' Lifted out of [.cloneLaplaceState()] so that a caller with a point of
#' its own can assemble the same quantities there. That is not a
#' convenience. `.cloneLaplaceState()` moves `v` for the clones whose mode
#' did not settle and does **not** reassemble, so its returned `A` and `C`
#' belong to the point before that move, and anything reading both as a
#' matched pair is reading a covariance from one point and a location from
#' another.
#'
#' @param dat Output of `.sternaData()`.
#' @param bmat Sample by `K` matrix of basis values.
#' @param cl,sm Clone and sample index per observation.
#' @param cnt Observed counts.
#' @param theta Dispersion.
#' @param prec,pmean Prior precision and mean, amplitude last.
#' @param K Components.
#' @param v Clone by `K` matrix of `(eta, log s)` to evaluate at.
#' @return A list with `gr` (score), `A` (expected information) and `C`
#'   (observed Hessian), each at `v`.
#' @keywords internal
.cloneInfo <- function(dat, bmat, cl, sm, cnt, theta, prec, pmean, K, v) {
  nC <- nrow(v)
  sd <- .shapeDerivs(bmat, v[, seq_len(K - 1L), drop = FALSE], cl, sm)
  mu <- exp(dat$log.depth + v[cl, K] + sd$lh)
  ## Score and weight of the negative binomial in log mu. G is the score,
  ## W the observed information, and W is strictly positive for any count
  ## and any positive mean.
  G <- cnt - (cnt + theta) * mu / (theta + mu)
  W <- (cnt + theta) * theta * mu / (theta + mu)^2
  ## J is d log mu / d v: the shape derivatives in the weights and exactly
  ## one in the amplitude, because log mu is linear in log s.
  J <- cbind(sd$q, 1)
  gr <- matrix(0, nC, K)
  A <- array(0, c(nC, K, K))
  Cc <- array(0, c(nC, K, K))
  for (m in seq_len(K)) {
    gr[, m] <- as.vector(rowsum(G * J[, m], cl, reorder = TRUE))
    for (n in seq_len(K)) {
      a <- as.vector(rowsum(W * J[, m] * J[, n], cl, reorder = TRUE))
      A[, m, n] <- a
      ## The observed Hessian differs by the curvature of log mu itself,
      ## which is zero except in the weight block.
      Cc[, m, n] <- if (m < K && n < K) {
        a - as.vector(rowsum(G * sd$hh[, m, n], cl, reorder = TRUE))
      } else a
    }
  }
  for (m in seq_len(K)) {
    gr[, m] <- gr[, m] - (v[, m] - pmean[m]) * prec[m]
    A[, m, m] <- A[, m, m] + prec[m]
    Cc[, m, m] <- Cc[, m, m] + prec[m]
  }
  list(gr = gr, A = A, C = Cc)
}

#' Conditional modes of the clone parameters, with no fallback
#'
#' [.cloneLaplaceState()] cannot be used where the modes themselves are
#' the answer. It replaces a clone's weight mode with the prior mean when
#' its Newton has not settled, by design and for the quadrature rule that
#' is its job, so anything reading its `v` as a mode reads a prior mean
#' for some clones.
#'
#' @param dat,bmat,cl,sm,cnt,theta,prec,pmean,K As in [.cloneInfo()].
#' @param n.step Iteration cap.
#' @param tol Largest remaining step that stops the loop.
#' @return A clone by `K` matrix of `(eta, log s)` at the modes.
#' @keywords internal
.cloneModes <- function(dat, bmat, cl, sm, cnt, theta, prec, pmean, K,
                        n.step = 300L, tol = 1e-11) {
  nC <- dat$nClone
  km <- seq_len(K - 1L)
  v <- matrix(0, nC, K)
  if (K > 1L) v[, km] <- rep(pmean[km], each = nC)
  sd0 <- .shapeDerivs(bmat, v[, km, drop = FALSE], cl, sm)
  agg <- rowsum(cbind(cnt, exp(dat$log.depth + sd0$lh)), cl, reorder = TRUE)
  ## A clone with no counts at all has no moment estimate
  v[, K] <- ifelse(agg[, 1L] > 0,
                   log(pmax(agg[, 1L], .Machine$double.eps)) - log(agg[, 2L]),
                   pmean[K])
  damp <- rep(1, nC)
  prev <- rep(Inf, nC)
  for (it in seq_len(n.step)) {
    info <- .cloneInfo(dat, bmat, cl, sm, cnt, theta, prec, pmean, K, v)
    g <- apply(abs(info$gr), 1L, max)
    ## Backtracking per clone, not globally: one oscillating clone must
    ## not slow the other thousand.
    worse <- is.finite(prev) & g > prev
    damp[worse] <- damp[worse] / 2
    damp[!worse] <- pmin(damp[!worse] * 1.5, 1)
    prev <- g
    La <- .cholStack(info$A)
    d <- .backSolveTStack(La, .forwardSolveStack(La, info$gr))
    d <- pmax(pmin(d, 2), -2) * damp
    v <- v + d
    if (max(abs(d)) < tol) break
  }
  v
}

#' Conditional mode and curvature of one clone's weights and amplitude
#'
#' The state every adaptive rule needs: where each clone's conditional is
#' centered and how wide it is. Written over
#' \eqn{v = (\eta_1, \ldots, \eta_{K-1}, \log s)}.
#'
#' @section Two curvatures, and which one the map must use:
#' `C` is the observed Hessian at the mode. `A` is the expected
#' information \eqn{J'WJ + P}, which is `C` plus
#' \eqn{\sum_c G_c \partial^2 \log\mu_c / \partial v^2} and is positive
#' definite for every clone by construction.
#'
#' The map is built from `C`, and the reason is the convergence
#' condition: an adaptive Gauss-Hermite rule converges only where every
#' eigenvalue of \eqn{M'CM} exceeds one half. With \eqn{M = L_C^{-\top}}
#' that quantity is the identity, so the condition holds by
#' construction. Building the map from `A` instead looks safer, because
#' `A` cannot fail to factor, and it does not work.
#'
#' @param dat Output of [.sternaData()].
#' @param psi Shared parameters.
#' @param K Number of components.
#' @param n.step Most Newton steps to take. The loop stops early once
#'   every coordinate has settled, so this is a cap and not a cost.
#' @param step.max Largest step in any coordinate, per iteration.
#' @param tol Largest remaining step that stops the loop.
#' @param settle Largest remaining step for which a clone's own mode is
#'   used rather than the prior.
#' @return A list with the mode `v` (clone by `K`), the map factor `L`,
#'   the expected information `A`, the observed Hessian `C`, the
#'   per-clone `log.det.L`, the `n.fallback` count and the `steps` taken.
#'
#'   `A` and `C` are assembled **before** the fallback moves `v` for the
#'   clones that did not settle, so for those clones the curvature and the
#'   location are from different points. That is harmless here, because
#'   the map `L` is replaced for exactly those clones and `A`/`C` are not
#'   read for them, and it is why `ok` is returned. A caller that wants a
#'   matched pair has to assemble its own with [.cloneInfo()].
#' @keywords internal
.cloneLaplaceState <- function(dat, psi, K, n.step = 60L, step.max = 2,
                               tol = 1e-10, settle = 1e-4) {
  K <- as.integer(K)
  cl <- dat$clone
  sm <- dat$sample
  nC <- dat$nClone
  cnt <- dat$count
  theta <- exp(as.numeric(psi$log.theta))
  s.mu <- as.numeric(psi$s.mu)
  s.sd <- exp(as.numeric(psi$log.s.sd))
  bmat <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
  eta.mu <- if (K > 1L) {
    as.numeric(psi$eta.mu)[seq_len(K - 1L)]
  } else numeric(0L)
  eta.sd <- exp(as.numeric(psi$log.eta.sd))

  ## Prior precision, diagonal, and the prior mean. The amplitude is
  ## last so that the one-component case is the same code with no weight
  ## block at all.
  prec <- c(rep(1 / eta.sd^2, max(K - 1L, 0L)), 1 / s.sd^2)
  pmean <- c(eta.mu, s.mu)

  ## Start at the prior mean in the weights and at the moment estimate in
  ## the amplitude given them, which is where the one-component rule has
  ## always started.
  v <- matrix(0, nC, K)
  if (K > 1L) v[, seq_len(K - 1L)] <- rep(eta.mu, each = nC)
  sd0 <- .shapeDerivs(bmat, v[, seq_len(K - 1L), drop = FALSE], cl, sm)
  agg <- rowsum(cbind(cnt, exp(dat$log.depth + sd0$lh)), cl, reorder = TRUE)
  v[, K] <- unname(log(agg[, 1L]) - log(agg[, 2L]))

  assemble <- function(v) {
    sd <- .shapeDerivs(bmat, v[, seq_len(K - 1L), drop = FALSE], cl, sm)
    lmu <- dat$log.depth + v[cl, K] + sd$lh
    mu <- exp(lmu)
    ## Score and weight of the negative binomial in log mu. G is the
    ## score, W the observed information, and W is strictly positive for
    ## any count and any positive mean.
    G <- cnt - (cnt + theta) * mu / (theta + mu)
    W <- (cnt + theta) * theta * mu / (theta + mu)^2
    ## J is d log mu / d v: the shape derivatives in the weights and
    ## exactly one in the amplitude, because log mu is linear in log s.
    J <- cbind(sd$q, 1)
    gr <- matrix(0, nC, K)
    A <- array(0, c(nC, K, K))
    Cc <- array(0, c(nC, K, K))
    for (m in seq_len(K)) {
      gr[, m] <- as.vector(rowsum(G * J[, m], cl, reorder = TRUE))
      for (n in seq_len(K)) {
        a <- as.vector(rowsum(W * J[, m] * J[, n], cl, reorder = TRUE))
        A[, m, n] <- a
        ## The observed Hessian differs by the curvature of log mu
        ## itself, which is zero except in the weight block.
        Cc[, m, n] <- if (m < K && n < K) {
          a - as.vector(rowsum(G * sd$hh[, m, n], cl, reorder = TRUE))
        } else a
      }
    }
    for (m in seq_len(K)) {
      gr[, m] <- gr[, m] - (v[, m] - pmean[m]) * prec[m]
      A[, m, m] <- A[, m, m] + prec[m]
      Cc[, m, m] <- Cc[, m, m] + prec[m]
    }
    list(gr = gr, A = A, C = Cc)
  }

  ## The mode has to be found properly, not approximately.
  steps <- 0L
  for (it in seq_len(n.step)) {
    st <- assemble(v)
    La <- .cholStack(st$A)
    d <- .backSolveTStack(La, .forwardSolveStack(La, st$gr))
    d <- pmax(pmin(d, step.max), -step.max)
    v <- v + d
    steps <- it
    if (max(abs(d)) < tol) break
  }
  st <- assemble(v)
  La <- .cholStack(st$A)
  last <- .backSolveTStack(La, .forwardSolveStack(La, st$gr))
  settled <- apply(abs(last), 1L, max) < settle
  L <- .cholStack(st$C, strict = FALSE)
  okL <- .cholOK(L)
  floor.val <- min(prec)
  if (any(okL)) {
    inv2 <- matrix(0, nC, K)
    for (k in seq_len(K)) {
      e <- rep(0, K)
      e[k] <- 1
      inv2 <- inv2 + .backSolveTStack(L, e)^2
    }
    pr.sd <- 1 / sqrt(prec)
    wide <- rep(FALSE, nC)
    for (m in seq_len(K)) {
      wide <- wide | (is.finite(inv2[, m]) & sqrt(inv2[, m]) > pr.sd[m])
    }
    wide <- wide & okL
    ## The floor is only ever applied to the handful of clones that need it
    for (i in which(wide)) {
      Ci <- matrix(st$C[i, , ], K, K)
      e <- eigen((Ci + t(Ci)) / 2, symmetric = TRUE)
      Cf <- e$vectors %*% (pmax(e$values, floor.val) * t(e$vectors))
      st$C[i, , ] <- Cf
    }
    if (any(wide)) {
      L2 <- .cholStack(st$C, strict = FALSE)
      L[wide, , ] <- L2[wide, , ]
      okL <- .cholOK(L)
    }
  } else {
    wide <- rep(FALSE, nC)
  }
  ok <- settled & okL
  n.fallback <- sum(!ok)
  if (n.fallback > 0L) {
    j <- which(!ok)
    if (K > 1L) {
      v[j, seq_len(K - 1L)] <- rep(eta.mu, each = length(j))
      sdf <- .shapeDerivs(bmat, v[, seq_len(K - 1L), drop = FALSE], cl, sm)
      keep <- cl %in% j
      for (it in seq_len(8L)) {
        mu <- exp(dat$log.depth + v[cl, K] + sdf$lh)
        gr <- as.vector(rowsum(cnt - (cnt + theta) * mu / (theta + mu), cl,
                               reorder = TRUE)) - (v[, K] - s.mu) / s.sd^2
        he <- as.vector(rowsum((cnt + theta) * theta * mu / (theta + mu)^2,
                               cl, reorder = TRUE)) + 1 / s.sd^2
        d <- pmax(pmin(gr / he, step.max), -step.max)
        v[j, K] <- v[j, K] + d[j]
      }
      mu <- exp(dat$log.depth + v[cl, K] + sdf$lh)
      he <- as.vector(rowsum((cnt + theta) * theta * mu / (theta + mu)^2,
                             cl, reorder = TRUE)) + 1 / s.sd^2
      L[j, , ] <- 0
      for (m in seq_len(K - 1L)) L[j, m, m] <- sqrt(prec[m])
      L[j, K, K] <- sqrt(he[j])
    }
  }
  ld <- rep(0, nC)
  for (m in seq_len(K)) ld <- ld + log(L[, m, m])
  list(v = v, L = L, A = st$A, C = st$C, log.det.L = ld,
       n.fallback = n.fallback, ok = ok, steps = steps,
       n.unsettled = sum(!settled), n.capped = sum(wide))
}

#' Restrict flat observation data to a subset of clones
#'
#' The flat index vectors [.sternaData()] builds are the whole cohort, so
#' scoring part of it needs them filtered and the clone index renumbered.
#' `obs` and `cens` are positions into the observation vectors, so they
#' are remapped rather than filtered in place.
#'
#' @param dat Output of [.sternaData()].
#' @param keep Clone indices to retain, in increasing order.
#' @return A `dat` describing those clones only.
#' @keywords internal
.sternaDataSubset <- function(dat, keep) {
  take <- dat$clone %in% keep
  pos <- cumsum(take)
  new.clone <- match(dat$clone[take], keep)
  obs <- pos[intersect(dat$obs, which(take))]
  cens.in <- dat$cens[dat$cens %in% which(take)]
  out <- dat
  out$clone <- new.clone
  out$sample <- dat$sample[take]
  out$count <- dat$count[take]
  out$depth <- dat$depth[take]
  out$log.depth <- dat$log.depth[take]
  out$obs <- obs
  out$cens <- pos[cens.in]
  out$cens.q <- dat$cens.q[match(cens.in, dat$cens)]
  out$lgy1 <- lgamma(out$count[out$obs] + 1)
  out$nClone <- length(keep)
  out$nObs <- sum(take)
  out
}

#' Per-clone marginal likelihood by adaptive quadrature
#'
#' The integral [selectK()] scores a held-out clone with:
#' \deqn{p(y_i \mid \psi) = \int \prod_c f(y_{ic} \mid \mu_{ic})\,
#'   \prod_k \phi(\eta_{ik}; \eta_\mu, \eta_\sigma)\,
#'   \phi(u_i; s_\mu, s_\sigma)\, d\eta_i\, du_i}
#' with \eqn{u_i = \log s_i} and
#' \eqn{\log \mu_{ic} = \log n_c + u_i +
#'   \log\sum_k e^{\eta_{ik}} b_k(t_c) - \log\sum_k e^{\eta_{ik}}}.
#'
#' Every dimension is centered on that clone's own conditional mode and
#' scaled by its own conditional curvature, by the map in
#' [.backSolveTStack()]. `mode = "prior"` instead places the weight nodes
#' on the prior and adapts only the amplitude, which is what shipped
#' first; it is kept as an independent integrator and as the reference
#' these two are checked against each other.
#'
#' @param dat Output of [.sternaData()].
#' @param psi Shared parameters: `log.gamma`, `log.theta`, `eta.mu`,
#'   `log.eta.sd`, `s.mu`, `log.s.sd`.
#' @param K Number of components.
#' @param n.node Nodes per dimension.
#' @param mode `"prior"`, the default, places the weight nodes on the
#'   prior and adapts only the amplitude. `"adaptive"` centers and
#'   scales every dimension on each clone's own conditional. See the
#'   section on which to use.
#' @param state Output of [.cloneLaplaceState()], when the caller already
#'   has it.
#' @return A numeric vector of `-log p(y_i | psi)`, one per clone of
#'   `dat`, in clone order.
#' @keywords internal
.cloneMarginal <- function(dat, psi, K, n.node,
                           mode = c("prior", "adaptive"), state = NULL) {
  mode <- match.arg(mode)
  K <- as.integer(K)
  n.node <- .oneCount(n.node, "n.node")
  if (n.node < 1L) {
    cli::cli_abort("{.arg n.node} must be at least 1, not {.val {n.node}}.")
  }
  if (identical(mode, "prior")) {
    return(.cloneMarginalPrior(dat, psi, K, n.node))
  }

  cl <- dat$clone
  nC <- dat$nClone
  cnt <- dat$count
  theta <- exp(as.numeric(psi$log.theta))
  s.mu <- as.numeric(psi$s.mu)
  s.sd <- exp(as.numeric(psi$log.s.sd))
  bmat <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
  eta.mu <- if (K > 1L) {
    as.numeric(psi$eta.mu)[seq_len(K - 1L)]
  } else numeric(0L)
  eta.sd <- exp(as.numeric(psi$log.eta.sd))

  ## A clone never seen cannot have an amplitude.
  tot <- as.vector(rowsum(cnt, cl, reorder = TRUE))
  if (any(tot <= 0)) {
    cli::cli_abort(c(
      "{sum(tot <= 0)} clone{?s} ha{?s/ve} no positive count anywhere.",
      x = "For example clone {.val {which(tot <= 0)[1L]}}.",
      i = "Amplitude is unidentified for a clone that was never seen.
           Raise {.arg min.timepoints} in {.fn combineTrajectories}."
    ))
  }

  if (is.null(state)) state <- .cloneLaplaceState(dat, psi, K)

  if (state$n.fallback > 0L && state$n.fallback < nC) {
    keep <- which(state$ok)
    drop <- which(!state$ok)
    out <- numeric(nC)
    sub <- state
    sub$v <- state$v[keep, , drop = FALSE]
    sub$L <- state$L[keep, , , drop = FALSE]
    sub$log.det.L <- state$log.det.L[keep]
    sub$n.fallback <- 0L
    sub$ok <- rep(TRUE, length(keep))
    out[keep] <- .cloneMarginal(.sternaDataSubset(dat, keep), psi, K,
                                n.node, mode = "adaptive", state = sub)
    out[drop] <- .cloneMarginalPrior(.sternaDataSubset(dat, drop), psi, K,
                                     n.node)
    return(out)
  }
  if (state$n.fallback >= nC) {
    return(.cloneMarginalPrior(dat, psi, K, n.node))
  }

  gh <- .gaussHermite(n.node)
  idx <- as.matrix(expand.grid(rep(list(seq_len(n.node)), K)))

  ## Constant across the grid: the Jacobian of the map, 2^(K/2) over the
  ## determinant of the Cholesky factor.
  ljac <- (K / 2) * log(2) - state$log.det.L

  first <- TRUE
  acc.max <- rep(-Inf, nC)
  acc.sum <- rep(0, nC)
  for (g in seq_len(nrow(idx))) {
    xg <- gh$x[idx[g, ]]
    v <- state$v + sqrt(2) * .backSolveTStack(state$L, xg)

    sdv <- .shapeDerivs(bmat, v[, seq_len(K - 1L), drop = FALSE], cl,
                        dat$sample)
    lmu <- dat$log.depth + v[cl, K] + sdv$lh
    ll <- numeric(dat$nObs)
    if (length(dat$obs)) {
      ll[dat$obs] <- .dnbinomLog(cnt[dat$obs], lmu[dat$obs], theta,
                                 dat$lgy1)
    }
    if (length(dat$cens)) {
      ll[dat$cens] <- stats::pnbinom(dat$cens.q, size = theta,
                                     mu = exp(lmu[dat$cens]), log.p = TRUE)
    }

    ## The prior is evaluated rather than absorbed, because the nodes are
    ## no longer placed on it.
    lp <- stats::dnorm(v[, K], s.mu, s.sd, log = TRUE)
    for (j in seq_len(K - 1L)) {
      lp <- lp + stats::dnorm(v[, j], eta.mu[j], eta.sd, log = TRUE)
    }

    lv <- as.vector(rowsum(ll, cl, reorder = TRUE)) + lp + ljac +
      sum(log(gh$w[idx[g, ]])) + sum(xg^2)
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
  out <- -(acc.max + log(acc.sum))
  if (any(!is.finite(out))) {
    cli::cli_abort(c(
      "{sum(!is.finite(out))} clone{?s} gave a non-finite marginal.",
      x = "At {.val {K}} component{?s} with {.val {n.node}} node{?s} per
           dimension.",
      i = "Every term in the grid underflowed, which means the shared
           parameters put the clone's observations outside the range its
           own conditional can reach. {.fn selectK} reports this as a
           group it could not score."
    ))
  }
  out
}
