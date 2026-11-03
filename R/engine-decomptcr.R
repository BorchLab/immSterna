#' @importFrom RTMB dnorm
#' @importFrom stats median
NULL

#' Control the faithful DecompTCR engine
#'
#' Defaults are the applied-analysis values read from the published notebook.
#' The notebook sets `n.basis = 15`, `inverse.length.scale = 5` and
#' `n.iter = 100`.
#'
#' @param inverse.length.scale Prior scale on the network weights. Larger
#'   values let the basis change faster.
#' @param beta.prior Symmetric Dirichlet concentration.
#' @param hidden Hidden layer widths.
#' @param bias.prior.scaled Whether the bias prior is scaled by
#'   `inverse.length.scale`. The published code does not scale it. Changing
#'   this stops the engine being a reproduction, so it exists to be
#'   asserted against, not to be used.
#' @param max.day Day ceiling used by [.decomptcrPreprocess()]. The
#'   paper's cohort ran to day 732 and the model saw day 180, so
#'   everything it can say is about the first six months.
#' @param time.range Internal axis the day grid is mapped onto by
#'   [.decomptcrPreprocess()].
#' @param lr Learning rate.
#' @param n.iter Fixed iteration count. There is no convergence check: the
#'   published code constructs an `EarlyStopping` object and never calls
#'   it. The behavior is reproduced, the concealment is not, so the
#'   objective trace is recorded.
#' @param weight.decay Adam weight decay, applied to every parameter
#'   including the log scales.
#' @param clip.value Gradient clamp. Not a norm, despite
#'   `pyro.optim.ClippedAdam` calling its argument `clip_norm`: the
#'   implementation is `grad.clamp_(-clip_norm, clip_norm)`, which bounds
#'   every element independently and computes no norm at all. The two are
#'   different operators. On a 32 by 32 gradient of all ones a clamp at 10
#'   changes nothing, while a per-tensor norm clip would see a norm of 32
#'   and rescale every element by 0.3125.
#' @param lr.decay.final Final learning rate as a fraction of the initial
#'   one; the per-step decay is this raised to `1 / n.iter`.
#' @param betas Adam moment decay rates.
#' @param eps Adam epsilon.
#' @return A named list.
#' @examples
#' decomptcrControl(n.iter = 50L)
#' @export
decomptcrControl <- function(inverse.length.scale = 5,
                             beta.prior = 1.1,
                             hidden = c(32L, 32L),
                             bias.prior.scaled = FALSE,
                             max.day = 180,
                             time.range = c(-1, 1),
                             lr = 1e-2,
                             n.iter = 100L,
                             weight.decay = 1e-7,
                             clip.value = 10,
                             lr.decay.final = 0.1,
                             betas = c(0.9, 0.999),
                             eps = 1e-8) {
  if (!is.numeric(inverse.length.scale) || length(inverse.length.scale) != 1L ||
      !is.finite(inverse.length.scale) || inverse.length.scale <= 0) {
    cli::cli_abort("{.arg inverse.length.scale} must be one positive number.")
  }
  if (!is.numeric(beta.prior) || length(beta.prior) != 1L ||
      !is.finite(beta.prior) || beta.prior <= 0) {
    cli::cli_abort("{.arg beta.prior} must be one positive number.")
  }
  if (!identical(as.integer(hidden), c(32L, 32L))) {
    cli::cli_abort(c(
      "{.arg hidden} must be {.val {c(32L, 32L)}} for the faithful engine.",
      i = "Another architecture is a different model, so it would not be a
           reproduction. Use {.code engine = \"sterna\"} to change the basis."
    ))
  }
  if (!identical(bias.prior.scaled, FALSE)) {
    cli::cli_abort(c(
      "{.arg bias.prior.scaled} must be {.val FALSE} for the faithful engine.",
      i = "The published code scales the weight prior by the inverse length
           scale and leaves the bias prior unscaled."
    ))
  }
  if (length(time.range) != 2L || !is.numeric(time.range) ||
      any(!is.finite(time.range)) || time.range[2L] <= time.range[1L]) {
    cli::cli_abort("{.arg time.range} must be two finite increasing numbers.")
  }
  out <- list(inverse.length.scale = inverse.length.scale, beta.prior = beta.prior,
       hidden = as.integer(hidden), bias.prior.scaled = FALSE,
       max.day = max.day, time.range = time.range, lr = lr,
       n.iter = .oneCount(n.iter, "n.iter"), weight.decay = weight.decay,
       clip.value = clip.value, lr.decay.final = lr.decay.final,
       betas = betas, eps = eps)
  structure(out, class = c("decomptcrControl", "list"))
}

#' Reproduce the published preprocessing
#'
#' Everything upstream does between a frequency table and the matrix the
#' likelihood sees, which is more than the Methods describe.
#'
#' In order: drop observations after `max.day`; scatter onto the dense
#' grid of every whole day from zero to the last retained one, so that
#' days nobody was sampled on are present and empty; keep only clones seen
#' at `min.timepoints` or more strictly positive days; divide each clone
#' by its own maximum over time; divide each clone again by its own mean
#' over the days it was seen; and map the day grid linearly onto
#' `time.range`.
#'
#' @param freq A clone by sample matrix of frequencies, `NA` where the
#'   clone was not looked for and `0` where it was looked for and not
#'   found.
#' @param day Day of each column, whole and non-negative.
#' @param control Output of [decomptcrControl()].
#' @param min.timepoints Strictly positive observations a clone needs to
#'   be kept. Two is the published value, and it is a real selection: a
#'   clone that blazed once and vanished never enters the model.
#' @return A list with the dense `y`, the internal `times`, the logical
#'   `keep` over the input clones, and the per-clone `scale` divided out.
#' @keywords internal
.decomptcrPreprocess <- function(freq, day, control, min.timepoints = 2L) {
  if (!is.matrix(freq) || !is.numeric(freq)) {
    cli::cli_abort("{.arg freq} must be a numeric matrix.")
  }
  if (length(day) != ncol(freq) || !is.numeric(day) || anyNA(day) ||
      any(day < 0) || any(day != round(day))) {
    cli::cli_abort(c(
      "{.arg day} must give one whole non-negative day per column of {.arg freq}.",
      x = "{.arg freq} has {.val {ncol(freq)}} columns and {.arg day} has
           length {.val {length(day)}}."
    ))
  }
  neg <- which(freq < 0)
  if (length(neg)) {
    cli::cli_abort(c(
      "{length(neg)} frequenc{?y/ies} {?is/are} negative.",
      i = "A measured zero is zero and an unsampled cell is {.val NA}. The
           published code's {.val -1} is a sentinel it undoes again, not a
           value."
    ))
  }

  inside <- day <= control$max.day
  if (!any(inside)) {
    cli::cli_abort("No observation falls on or before day {control$max.day}.")
  }
  freq <- freq[, inside, drop = FALSE]
  day <- day[inside]
  grid <- 0:max(day)
  col <- match(day, grid)
  obs <- !is.na(freq)
  if (!any(obs)) cli::cli_abort("Every entry of {.arg freq} is missing.")
  oi <- which(obs, arr.ind = TRUE)
  cell <- cbind(oi[, "row"], col[oi[, "col"]])
  dup <- anyDuplicated(cell)
  if (dup > 0L) {
    cli::cli_abort(c(
      "A clone holds two measurements of the same day.",
      x = "Row {.val {cell[dup, 1L]}} has day {.val {grid[cell[dup, 2L]]}} twice.",
      i = "The published path would add them together. Resolve the
           duplicate rather than letting that happen quietly."
    ))
  }

  y <- matrix(NA_real_, nrow = nrow(freq), ncol = length(grid),
              dimnames = list(rownames(freq), NULL))
  y[cell] <- freq[obs]

  ## reason: a clone's row is mostly unsampled days by construction, so
  ## every summary over it has to skip them.
  pos <- rowSums(y > 0, na.rm = TRUE)
  keep <- pos >= min.timepoints
  if (!any(keep)) {
    cli::cli_abort(c(
      "No clone was seen at {min.timepoints} or more positive timepoints.",
      i = "Largest count was {.val {max(pos)}}."
    ))
  }
  y <- y[keep, , drop = FALSE]

  ## reason: as above, these are per-clone summaries over observed days.
  cmax <- apply(y, 1L, max, na.rm = TRUE)
  y <- y / cmax
  cmean <- rowMeans(y, na.rm = TRUE)
  y <- y / cmean

  list(
    y = y,
    times = seq(control$time.range[1L], control$time.range[2L],
                length.out = length(grid)),
    keep = keep,
    scale = cmax * cmean
  )
}

#' Flat observation vectors for the faithful engine
#'
#' The published model forms the full clone by time matrix and masks the
#' `NaN` entries with a likelihood that returns zero for them. Enumerating
#' only the observed pairs is the same arithmetic with a smaller tape.
#'
#' @param times Numeric times on the internal axis.
#' @param y A clone by time matrix, `NA` where the clone was not sampled.
#' @return A named list of plain vectors and matrices.
#' @keywords internal
.decomptcrData <- function(times, y) {
  if (!is.matrix(y) || !is.numeric(y)) {
    cli::cli_abort("{.arg y} must be a numeric matrix.")
  }
  if (ncol(y) != length(times)) {
    cli::cli_abort(c(
      "{.arg y} has {.val {ncol(y)}} columns but {.arg times} has length {.val {length(times)}}.",
      i = "One column per evaluated time."
    ))
  }
  ## reason: Pyro's NanMaskedNormal masks on value.isfinite(), so an
  ## infinity is dropped exactly as a NaN is. is.na() would keep it and
  ## hand the likelihood a -Inf, which is a different model.
  keep <- is.finite(y)
  if (!any(keep)) cli::cli_abort("Every entry of {.arg y} is missing.")
  idx <- which(keep, arr.ind = TRUE)
  list(
    tm = matrix(times, ncol = 1L),
    ones = matrix(1, nrow = length(times), ncol = 1L),
    ## which(arr.ind) and y[keep] are both column-major, so these align.
    i = as.integer(idx[, "row"]), j = as.integer(idx[, "col"]),
    y = as.numeric(y[keep]),
    nClone = nrow(y), nTime = ncol(y), nObs = sum(keep)
  )
}

#' Evaluate the DecompTCR basis network
#'
#' One component's `1 -> 32 -> 32 -> 1` `tanh` network followed by a sigmoid,
#' written as matrix algebra so that it tapes.
#'
#' `torch.nn.Linear` holds its weight as `(out, in)` and computes `x W^T + b`.
#' Every `A` argument here is therefore already `W^T`, shape `(in, out)`, so
#' that the body is a plain `z %*% A + 1 b`. Doing the transpose at the call
#' site keeps the stored parameter in the same layout Pyro flattens, which is
#' what lets the fixture be compared element for element.
#'
#' @param tm A `T` by 1 matrix of internal times.
#' @param ones A `T` by 1 matrix of ones.
#' @param A1,b1,A2,b2,A3,b3 One component's transposed weights and its
#'   biases: `A1` 1 by 32, `b1` 1 by 32, `A2` 32 by 32, `b2` 1 by 32, `A3`
#'   32 by 1, `b3` 1 by 1.
#' @return A `T` by 1 matrix of values in `(0, 1)`.
#' @keywords internal
.decomptcrNet <- function(tm, ones, A1, b1, A2, b2, A3, b3) {
  z <- tanh(tm %*% A1 + ones %*% b1)
  z <- tanh(z %*% A2 + ones %*% b2)
  z <- z %*% A3 + ones %*% b3
  1 / (1 + exp(-z))
}

#' One component's transposed weights and biases, sliced from the parameter list
#'
#' @param p Parameter list.
#' @param k Component index.
#' @param H Hidden width.
#' @return A list of the six arguments [.decomptcrNet()] wants.
#' @keywords internal
.decomptcrLayers <- function(p, k, H) {
  rows <- ((k - 1L) * H + 1L):(k * H)
  list(A1 = p$W1[k, , drop = FALSE],
       b1 = p$b1[k, , drop = FALSE],
       A2 = t(p$W2[rows, , drop = FALSE]),
       b2 = p$b2[k, , drop = FALSE],
       A3 = t(p$W3[k, , drop = FALSE]),
       b3 = p$b3[k, , drop = FALSE])
}

#' The DecompTCR joint negative log density, as a closure over its data
#'
#' @param dat Output of [.decomptcrData()].
#' @param K Number of components.
#' @param peak Integer index, per component, of the time at which that
#'   component peaks. Passed as data on purpose: see the taping note in the
#'   source of this file.
#' @param control Output of [decomptcrControl()].
#' @return A function of the parameter list.
#' @keywords internal
.decomptcrNll <- function(dat, K, peak, control) {
  K <- as.integer(K)
  force(dat); force(peak); force(control)
  ell <- control$inverse.length.scale
  bp <- control$beta.prior
  H <- control$hidden[1L]
  sd.W <- c(ell / sqrt(1), ell / sqrt(H), ell / sqrt(H))
  sd.b <- c(1 / sqrt(1), 1 / sqrt(H), 1 / sqrt(H))

  function(p) {
    tm <- dat$tm
    ones <- dat$ones
    basis <- vector("list", K)
    for (k in seq_len(K)) {
      L <- .decomptcrLayers(p, k, H)
      bk <- .decomptcrNet(tm, ones, L$A1, L$b1, L$A2, L$b2, L$A3, L$b3)
      ## b / (max(b) + 1e-6), with the argmax supplied as data. The
      ## gradient of max routes entirely to the argmax element, so
      ## indexing it is exactly what PyTorch does, provided the index is
      ## still the argmax. .decomptcrPeaks() is what keeps it so.
      basis[[k]] <- bk / (bk[peak[k]] + 1e-6)
    }

    ex <- exp(p$beta.raw)
    den <- ex[, 1L]
    if (K > 1L) for (k in 2L:K) den <- den + ex[, k]
    gs <- exp(p$gene.scale)
    sdev <- exp(p$std.raw) * gs

    fit <- 0
    for (k in seq_len(K)) {
      fit <- fit + (ex[dat$i, k] / den[dat$i]) * basis[[k]][dat$j]
    }
    fit <- fit * gs[dat$i]

    nll <- -sum(RTMB::dnorm(dat$y, fit, sdev[dat$i], log = TRUE))

    nll <- nll - dat$nClone * (lgamma(K * bp) - K * lgamma(bp))
    if (bp != 1) {
      lbeta <- 0
      for (k in seq_len(K)) lbeta <- lbeta + sum(log(ex[, k] / den))
      nll <- nll - (bp - 1) * lbeta
    }

    nll <- nll - sum(RTMB::dnorm(p$W1, 0, sd.W[1L], log = TRUE))
    nll <- nll - sum(RTMB::dnorm(p$b1, 0, sd.b[1L], log = TRUE))
    nll <- nll - sum(RTMB::dnorm(p$W2, 0, sd.W[2L], log = TRUE))
    nll <- nll - sum(RTMB::dnorm(p$b2, 0, sd.b[2L], log = TRUE))
    nll <- nll - sum(RTMB::dnorm(p$W3, 0, sd.W[3L], log = TRUE))
    nll <- nll - sum(RTMB::dnorm(p$b3, 0, sd.b[3L], log = TRUE))
    nll
  }
}

#' Where each basis component peaks, in plain R
#'
#' Evaluated outside any tape, so that the index handed to [.decomptcrNll()] is
#' the argmax at the current parameters rather than the argmax frozen when the
#' tape was built.
#'
#' @param p Parameter list.
#' @param dat Output of [.decomptcrData()].
#' @param K Number of components.
#' @param control Output of [decomptcrControl()].
#' @return An integer vector of length `K`.
#' @keywords internal
.decomptcrPeaks <- function(p, dat, K, control) {
  H <- control$hidden[1L]
  vapply(seq_len(K), function(k) {
    L <- .decomptcrLayers(p, k, H)
    bk <- .decomptcrNet(dat$tm, dat$ones, L$A1, L$b1, L$A2, L$b2, L$A3, L$b3)
    which.max(as.vector(bk))
  }, integer(1L))
}

#' Fresh state for `ClippedAdam`
#'
#' @param n Number of parameters.
#' @return A named list of moment accumulators and a step counter.
#' @keywords internal
.clippedAdamState <- function(n) {
  list(m = numeric(n), v = numeric(n), step = 0L, lr = NA_real_)
}

#' One step of `pyro.optim.ClippedAdam`
#'
#' @param par Current parameters.
#' @param grad Gradient at `par`.
#' @param state From [.clippedAdamState()].
#' @param control Output of [decomptcrControl()].
#' @param lrd Per-step learning rate multiplier.
#' @return A list with the updated `par` and `state`.
#' @keywords internal
.clippedAdamStep <- function(par, grad, state, control, lrd) {
  lr <- if (state$step == 0L) control$lr * lrd else state$lr * lrd
  g <- pmin(pmax(grad, -control$clip.value), control$clip.value)
  step <- state$step + 1L
  if (control$weight.decay != 0) g <- g + control$weight.decay * par
  b1 <- control$betas[1L]
  b2 <- control$betas[2L]
  m <- b1 * state$m + (1 - b1) * g
  v <- b2 * state$v + (1 - b2) * g * g
  denom <- sqrt(v) + control$eps
  step.size <- lr * sqrt(1 - b2^step) / (1 - b1^step)
  list(par = par - step.size * m / denom,
       state = list(m = m, v = v, step = step, lr = lr))
}

#' Starting values matching Pyro's
#'
#' `AutoDelta` initializes from `init_to_median`, which draws 15 samples
#' from a site's prior and takes the element-wise median. For the Dirichlet
#' site the median is undefined for a multivariate distribution, so Pyro
#' falls back to `init_to_feasible` and lands on the uniform simplex point
#' every time; stored through `SoftmaxTransform`'s inverse that is
#' `log(1/K)` in every cell, which is deterministic rather than drawn.
#' `gene_scale` and `std` are ordinary `pyro.param`s initialized to zero.
#'
#' The network draws are random, and Pyro's stream cannot be reproduced in
#' R, so a fit started here and a fit started there differ. That is the
#' reason the engine is checked pointwise against a fixture rather than end
#' to end.
#'
#' @param K Number of components.
#' @param control Output of [decomptcrControl()].
#' @return A named list of parameters.
#' @keywords internal
.decomptcrInit <- function(K, control) {
  H <- control$hidden[1L]
  ell <- control$inverse.length.scale
  med <- function(n, sd) {
    apply(matrix(rnorm(15L * n, 0, sd), nrow = 15L), 2L, stats::median)
  }
  list(
    W1 = matrix(med(K * H, ell / sqrt(1)), K, H),
    b1 = matrix(med(K * H, 1 / sqrt(1)), K, H),
    W2 = matrix(med(K * H * H, ell / sqrt(H)), K * H, H),
    b2 = matrix(med(K * H, 1 / sqrt(H)), K, H),
    W3 = matrix(med(K * H, ell / sqrt(H)), K, H),
    b3 = matrix(med(K, 1 / sqrt(H)), K, 1L),
    beta.raw = matrix(log(1 / K), nrow = 0L, ncol = K),
    gene.scale = numeric(0L),
    std.raw = numeric(0L)
  )
}

#' Per-clone parameters, sized once the data are known
#'
#' @param par Output of [.decomptcrInit()].
#' @param n Number of clones.
#' @param K Number of components.
#' @return `par` with the clone-level blocks filled in.
#' @keywords internal
.decomptcrSizeClones <- function(par, n, K) {
  par$beta.raw <- matrix(log(1 / K), nrow = n, ncol = K)
  par$gene.scale <- numeric(n)
  par$std.raw <- numeric(n)
  par
}

#' Frequencies from a trajectory set, with the three observation states
#'
#' The faithful engine models frequency, not counts, so depth enters only here.
#' A pair outside a clone's observable block becomes `NA`, which is what the
#' published `NaN` means; a measured zero stays zero.
#'
#' @param x A [TrajectorySet-class].
#' @return A clone by sample matrix.
#' @keywords internal
.decomptcrFreq <- function(x) {
  fl <- .flattenTrajectories(x)
  y <- matrix(NA_real_, nrow = nrow(x), ncol = ncol(x), dimnames = dimnames(x))
  y[cbind(fl$clone, fl$sample)] <- fl$count / fl$depth
  y
}

#' Flatten and rebuild the basis network parameters
#'
#' `SternaFit` stores basis parameters as one matrix, so a component's whole
#' network is packed into one row: `W1`, `b1`, `W2`, `b2`, `W3`, `b3`, in that
#' order, with `W2` taken column-major as R stores it.
#'
#' @param par Parameter list.
#' @param K Number of components.
#' @param H Hidden width.
#' @return A `K` by `2 * H + H * H + H + H + 1` matrix.
#' @keywords internal
.decomptcrPackBasis <- function(par, K, H) {
  do.call(rbind, lapply(seq_len(K), function(k) {
    rows <- ((k - 1L) * H + 1L):(k * H)
    c(par$W1[k, ], par$b1[k, ], as.vector(par$W2[rows, , drop = FALSE]),
      par$b2[k, ], par$W3[k, ], par$b3[k, ])
  }))
}

#' @param basis.par Output of [.decomptcrPackBasis()].
#' @rdname dot-decomptcrPackBasis
#' @keywords internal
.decomptcrUnpackBasis <- function(basis.par, H) {
  K <- nrow(basis.par)
  cut <- cumsum(c(H, H, H * H, H, H, 1L))
  take <- function(k, i) {
    basis.par[k, (if (i == 1L) 1L else cut[i - 1L] + 1L):cut[i]]
  }
  list(
    W1 = do.call(rbind, lapply(seq_len(K), take, 1L)),
    b1 = do.call(rbind, lapply(seq_len(K), take, 2L)),
    W2 = do.call(rbind, lapply(seq_len(K), function(k) {
      matrix(take(k, 3L), H, H)
    })),
    b2 = do.call(rbind, lapply(seq_len(K), take, 4L)),
    W3 = do.call(rbind, lapply(seq_len(K), take, 5L)),
    b3 = matrix(vapply(seq_len(K), take, numeric(1L), 6L), ncol = 1L)
  )
}

#' Run the published optimizer, re-taping whenever a basis peak moves
#'
#' Separated from the fit so that it can be driven at a fixed starting point
#' and a fixed decay rate, which is what lets the optimizer itself be checked
#' against a Pyro trace rather than only the objective.
#'
#' @param dat Output of [.decomptcrData()].
#' @param K Number of components.
#' @param par Starting parameters.
#' @param control Output of [decomptcrControl()].
#' @param lrd Per-step learning rate multiplier.
#' @param n.iter Number of steps.
#' @return A list with the final `par` and `peak`, the `losses` recorded
#'   before each step, the `peaks` after each one with the starting state
#'   first, the number of `retapes`, and the final `gradient.norm`.
#' @keywords internal
.decomptcrOptimize <- function(dat, K, par, control, lrd, n.iter) {
  peak <- .decomptcrPeaks(par, dat, K, control)
  obj <- RTMB::MakeADFun(.decomptcrNll(dat, K, peak, control), par, silent = TRUE)
  v <- obj$par
  state <- .clippedAdamState(length(v))
  losses <- numeric(n.iter)
  peaks <- matrix(NA_integer_, nrow = n.iter + 1L, ncol = K)
  peaks[1L, ] <- peak
  retape <- 0L

  for (it in seq_len(n.iter)) {
    losses[it] <- obj$fn(v)
    upd <- .clippedAdamStep(v, as.vector(obj$gr(v)), state, control, lrd)
    v <- upd$par
    state <- upd$state
    par <- obj$env$parList(v)
    moved <- .decomptcrPeaks(par, dat, K, control)
    peaks[it + 1L, ] <- moved
    if (!identical(moved, peak)) {
      ## The tape froze the old argmax. PyTorch re-evaluates it every step,
      ## so the only faithful answer is to build a new tape.
      peak <- moved
      obj <- RTMB::MakeADFun(.decomptcrNll(dat, K, peak, control), par,
                             silent = TRUE)
      v <- obj$par
      retape <- retape + 1L
    }
  }
  list(par = par, peak = peak, losses = losses, peaks = peaks,
       retapes = retape, gradient.norm = max(abs(obj$gr(v))))
}

#' Fit the faithful DecompTCR engine
#'
#' @param x A [TrajectorySet-class].
#' @param K Number of components.
#' @param seed Seed for the initial network draws.
#' @param control Output of [decomptcrControl()].
#' @return A [SternaFit-class].
#' @keywords internal
.fitDecomptcr <- function(x, K, seed, control) {
  K <- .oneCount(K, "n.basis")
  if (K < 1L) cli::cli_abort("{.arg n.basis} must be at least 1.")
  H <- control$hidden[1L]

  day <- as.numeric(SummarizedExperiment::colData(x)[[x@timeVar]])
  if (any(day < 0) || any(day != round(day))) {
    cli::cli_abort(c(
      "{.arg time.by} must hold whole non-negative days for the faithful engine.",
      x = "Saw {.val {signif(range(day), 6)}}.",
      i = "The published preprocessing scatters observations onto a grid of
           whole days, so a fractional day has nowhere to go. Use
           {.code engine = \"sterna\"} for genuinely continuous time."
    ))
  }

  pre <- .decomptcrPreprocess(.decomptcrFreq(x), day, control)
  dat <- .decomptcrData(pre$times, pre$y)
  n <- dat$nClone
  if (K > n) {
    cli::cli_abort(c(
      "{.arg n.basis} is {.val {K}} but {.val {n}} clone{?s} survived the filter.",
      i = "The published filter keeps clones seen at two or more positive
           timepoints, on or before day {control$max.day}."
    ))
  }

  old <- .withSeed(seed)
  on.exit(.restoreSeed(old), add = TRUE)
  par <- .decomptcrSizeClones(.decomptcrInit(K, control), n, K)

  fit <- .decomptcrOptimize(dat, K, par, control,
                            control$lr.decay.final^(1 / control$n.iter),
                            control$n.iter)
  par <- fit$par
  peak <- fit$peak

  beta <- .softmaxRowsPlain(par$beta.raw)
  scale <- exp(par$gene.scale)
  rn <- rownames(pre$y)
  rownames(beta) <- rn
  colnames(beta) <- paste0("b", seq_len(K))
  names(scale) <- rn

  basis.par <- .decomptcrPackBasis(par, K, H)
  rownames(basis.par) <- paste0("b", seq_len(K))
  spec <- list(type = "decomptcr", hidden = control$hidden,
               inverse.length.scale = control$inverse.length.scale,
               time.range = control$time.range, max.day = control$max.day,
               n.time = dat$nTime, day.grid = seq_len(dat$nTime) - 1L,
               peak = peak)
  cfg <- c(list(engine = "decomptcr", n.basis = K), control)

  new("SternaFit",
      engine        = "decomptcr",
      methodVersion = .methodVersion("fit.decomptcr"),
      config        = cfg,
      basisSpec     = spec,
      basisPar      = basis.par,
      beta          = beta,
      scale         = scale,
      dispersion    = NA_real_,
      K             = K,
      timeMap       = list(day.grid = spec$day.grid,
                           time.range = control$time.range, peak = peak),
      convergence   = list(objective = fit$losses[length(fit$losses)],
                           iterations = control$n.iter,
                           status = NA_integer_,
                           message = "no convergence check upstream",
                           gradient.norm = fit$gradient.norm,
                           trace = fit$losses, retapes = fit$retapes,
                           peaks = fit$peaks,
                           clone.scale = pre$scale, noise = exp(par$std.raw)),
      seed          = as.integer(seed),
      sdreport      = NULL,
      data          = x,
      provenance    = .provenance(match.call(), cfg, seed,
                                  list(n.clone = n, n.obs = dat$nObs,
                                       n.dropped = sum(!pre$keep))))
}

#' Evaluate the faithful basis at given days
#'
#' The published normalization divides each component by its maximum over
#' the times it was evaluated at, so the answer depends on which times
#' those are. Evaluating at three days would renormalize by the largest of
#' three. The normalize here is therefore always taken over the whole
#' fitted day grid, which is what the fit itself saw.
#'
#' @param spec The `basisSpec` of a faithful fit.
#' @param basis.par Its `basisPar`.
#' @param day Days to evaluate at.
#' @return A `length(day)` by `K` matrix.
#' @keywords internal
.evalDecomptcrBasis <- function(spec, basis.par, day) {
  if (!is.numeric(day) || anyNA(day) || any(!is.finite(day))) {
    cli::cli_abort("{.arg times} must be finite and numeric.")
  }
  last <- spec$n.time - 1L
  if (any(day < 0) || any(day > last)) {
    cli::cli_abort(c(
      "{sum(day < 0 | day > last)} day{?s} fall{?s/} outside the fitted grid.",
      x = "The fit covers days {.val {c(0, last)}}; saw {.val {signif(range(day), 6)}}.",
      i = "The published preprocessing stops at day {spec$max.day}, so the
           basis says nothing beyond it."
    ))
  }
  H <- spec$hidden[1L]
  K <- nrow(basis.par)
  lo <- spec$time.range[1L]
  hi <- spec$time.range[2L]
  toAxis <- function(d) lo + (hi - lo) * d / last
  par <- .decomptcrUnpackBasis(basis.par, H)

  grid <- toAxis(seq_len(spec$n.time) - 1L)
  u <- toAxis(day)
  out <- vapply(seq_len(K), function(k) {
    L <- .decomptcrLayers(par, k, H)
    full <- .decomptcrNet(matrix(grid, ncol = 1L),
                          matrix(1, length(grid), 1L),
                          L$A1, L$b1, L$A2, L$b2, L$A3, L$b3)
    here <- .decomptcrNet(matrix(u, ncol = 1L), matrix(1, length(u), 1L),
                          L$A1, L$b1, L$A2, L$b2, L$A3, L$b3)
    as.vector(here) / (max(as.vector(full)) + 1e-6)
  }, numeric(length(day)))
  matrix(out, nrow = length(day), ncol = K,
         dimnames = list(NULL, rownames(basis.par)))
}

#' Softmax over the rows of a plain numeric matrix
#'
#' @param z A matrix.
#' @return The same shape, with rows summing to 1.
#' @keywords internal
.softmaxRowsPlain <- function(z) {
  ex <- exp(z - apply(z, 1L, max))
  ex / rowSums(ex)
}
