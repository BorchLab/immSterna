#' @importFrom stats rgamma rnbinom rnorm runif dbeta plogis setNames
NULL

#' Simulate clonal trajectories from a stated generative model
#'
#' Generates a cohort under the model the `sterna` engine assumes, with every
#' quantity the engine estimates recorded as truth, so that recovery can be
#' measured rather than asserted.
#'
#' @section The model:
#' \deqn{\eta_g \sim N(\delta z_g, \sigma_g^2), \quad w_g =
#' \mathrm{softmax}(\eta_g)}
#' \deqn{\beta_i \sim \mathrm{Dirichlet}(c\, w_{g(i)}), \quad
#' s_i \sim \mathrm{LogNormal}}
#' \deqn{\mu_i(t) = s_i \sum_k \beta_{ik} b_k(t), \quad
#' k_{ic} \sim \mathrm{NegBin}(n_c \mu_i(t_c), \theta)}
#'
#' @param n.group Number of groups, the nesting unit.
#' @param n.clone Clones per group.
#' @param times Design timepoints. Never binned downstream.
#' @param K Number of true basis components.
#' @param basis `"beta"` for interior bumps, `"monotone"` for alternating
#'   rises and falls.
#' @param depth Sequencing depth. A scalar for a constant depth, or a
#'   length-two range sampled log-uniformly per sample.
#' @param theta Negative binomial dispersion. Larger is less overdispersed.
#' @param anchor Number of clones per component per group placed next to a
#'   vertex of the simplex. Zero, the default, leaves every clone a
#'   mixture, and the truth basis is then not identified.
#' @param anchor.purity Weight an anchor clone puts on its own component.
#'   Not one: a weight of exactly one has no finite softmax
#'   representation, so a fit asked to reproduce it sends a parameter to
#'   infinity.
#' @param amplitude Length-two range of peak clone frequency `s_i`.
#' @param conc Dirichlet concentration. Larger concentrates clones on their
#'   group's mean shape.
#' @param group.sd Between-group standard deviation of shape, on the logit
#'   scale.
#' @param condition A character vector of condition labels, one per group,
#'   or `NULL` for a single condition.
#' @param condition.effect Length-`K` shift added to the logit shape of
#'   groups in the second condition level. Adding a constant to every
#'   component is a no-op, so the effect is really `K - 1` dimensional.
#' @param ragged Whether to drop timepoints per group, giving the irregular
#'   design real cohorts have.
#' @param min.times Fewest timepoints a group may keep when `ragged`.
#' @param phase.sd Standard deviation of a per-clone time shift, in the
#'   units of `times`. See the misspecification knob.
#' @param min.timepoints Passed to [combineTrajectories()].
#' @param seed Required. A factorization is only weakly identified, so an
#'   unseeded simulation is not a fixture.
#'
#' @return A [TrajectorySet-class] whose `metadata()` carries `truth`.
#'
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 20, K = 2, seed = 1)
#' str(S4Vectors::metadata(tr)$truth, max.level = 1)
#' @export
simulateTrajectories <- function(n.group = 10L,
                                 n.clone = 200L,
                                 times = c(0, 30, 90, 180, 365),
                                 K = 3L,
                                 basis = c("beta", "monotone"),
                                 depth = 3e4,
                                 theta = 20,
                                 anchor = 0L, anchor.purity = 0.98,
                                 amplitude = c(1e-5, 1e-2),
                                 conc = 10,
                                 group.sd = 0.5,
                                 condition = NULL,
                                 condition.effect = 0,
                                 ragged = TRUE,
                                 min.times = 3L,
                                 phase.sd = 0,
                                 min.timepoints = 1L,
                                 seed) {
  if (missing(seed)) {
    cli::cli_abort(c(
      "{.arg seed} has no default.",
      i = "A basis decomposition is permutation invariant and only weakly
      identified, so an unseeded simulation is not a fixture."
    ))
  }
  basis <- match.arg(basis)
  n.group <- .oneCount(n.group, "n.group")
  n.clone <- .oneCount(n.clone, "n.clone")
  K <- .oneCount(K, "K")
  min.times <- .oneCount(min.times, "min.times")
  if (n.group < 1L || n.clone < 1L || K < 1L) {
    cli::cli_abort("{.arg n.group}, {.arg n.clone} and {.arg K} must all be at least 1.")
  }
  if (!is.numeric(times) || length(times) < 2L || anyNA(times) || anyDuplicated(times)) {
    cli::cli_abort("{.arg times} must be at least two distinct finite times.")
  }
  times <- sort(times)
  if (ragged && min.times > length(times)) {
    cli::cli_abort("{.arg min.times} ({min.times}) exceeds the {length(times)} design timepoints.")
  }
  if (!is.numeric(amplitude) || length(amplitude) != 2L || any(amplitude <= 0) ||
      amplitude[1L] >= amplitude[2L]) {
    cli::cli_abort("{.arg amplitude} must be an increasing pair of positive frequencies.")
  }
  if (!is.numeric(depth) || !length(depth) %in% c(1L, 2L) || any(depth <= 0)) {
    cli::cli_abort("{.arg depth} must be one positive number, or a range of two.")
  }
  if (!is.numeric(theta) || length(theta) != 1L || theta <= 0) {
    cli::cli_abort("{.arg theta} must be a single positive number.")
  }
  anchor <- .oneCount(anchor, "anchor")
  if (!is.numeric(anchor.purity) || length(anchor.purity) != 1L ||
      !is.finite(anchor.purity) || anchor.purity <= 0 ||
      anchor.purity >= 1) {
    cli::cli_abort(c(
      "{.arg anchor.purity} must be one number strictly between 0 and 1.",
      x = "Got {.val {anchor.purity}}."
    ))
  }
  ## The 1/K floor is a property of being an anchor, so it is checked
  ## where anchors are used and not before.
  if (anchor > 0L && K == 1L) {
    cli::cli_abort(c(
      "{.arg anchor} does not apply at one component.",
      i = "An anchor clone is one that loads on its own component rather
           than the others, and with one component there are no others.
           Accepting the argument and ignoring it would hide that."
    ))
  }
  if (anchor > 0L && anchor.purity <= 1 / K) {
    cli::cli_abort(c(
      "{.arg anchor.purity} must exceed {.val {1/K}} at {.val {K}} components.",
      x = "Got {.val {anchor.purity}}.",
      i = "At or below {.val {1/K}} an anchor clone puts no more weight on
           its own component than on the others, so it is not an anchor."
    ))
  }
  if (anchor * K > n.clone) {
    cli::cli_abort(c(
      "{.arg anchor} needs {.val {anchor * K}} clones per group but {.arg n.clone} is {.val {n.clone}}.",
      i = "Each of the {K} component{?s} takes {anchor} pure clone{?s}."
    ))
  }
  if (!is.numeric(conc) || length(conc) != 1L || conc <= 0) {
    cli::cli_abort("{.arg conc} must be a single positive number.")
  }
  if (length(condition.effect) == 1L) condition.effect <- rep(condition.effect, K)
  if (length(condition.effect) != K) {
    cli::cli_abort("{.arg condition.effect} must have length 1 or {K}, not {length(condition.effect)}.")
  }
  groups <- sprintf("g%02d", seq_len(n.group))
  if (is.null(condition)) {
    condition <- rep("none", n.group)
  } else {
    condition <- as.character(condition)
    if (length(condition) != n.group) {
      cli::cli_abort("{.arg condition} must have one label per group, so length {n.group}, not {length(condition)}.")
    }
  }
  cond.levels <- unique(condition)
  z <- if (length(cond.levels) > 1L) as.integer(condition == cond.levels[2L]) else integer(n.group)

  old <- .withSeed(seed)
  on.exit(.restoreSeed(old), add = TRUE)

  ## Truth basis. Peaks spread over the observed range.
  bspec <- .trueBasisSpec(K, range(times), basis)

  ## Group mean shapes on the logit scale, then the simplex.
  eta <- matrix(stats::rnorm(n.group * K, sd = group.sd), n.group, K)
  eta <- eta + outer(z, condition.effect)
  eta[, K] <- 0
  w <- exp(eta - apply(eta, 1L, max))
  w <- w / rowSums(w)
  dimnames(w) <- list(groups, paste0("b", seq_len(K)))

  ## Sampling design, ragged per group.
  keep.times <- lapply(seq_len(n.group), function(g) {
    if (!ragged) return(times)
    n <- sample(seq(min.times, length(times)), 1L)
    sort(sample(times, n))
  })
  smp.group <- rep(groups, vapply(keep.times, length, integer(1L)))
  smp.time <- unlist(keep.times, use.names = FALSE)
  samples <- sprintf("%s_t%g", smp.group, smp.time)
  nS <- length(samples)
  smp.depth <- if (length(depth) == 1L) {
    rep(depth, nS)
  } else {
    exp(stats::runif(nS, log(depth[1L]), log(depth[2L])))
  }

  clone.id <- rep(sprintf("c%04d", seq_len(n.clone)), times = n.group)
  clone.group <- rep(groups, each = n.clone)
  nC <- length(clone.id)
  gi <- match(clone.group, groups)

  alpha <- conc * w[gi, , drop = FALSE]
  gam <- matrix(stats::rgamma(nC * K, shape = as.vector(alpha)), nC, K)
  beta <- gam / rowSums(gam)

  if (anchor > 0L && K > 1L) {
    within <- rep(seq_len(n.clone), times = n.group)
    pure <- within <= anchor * K
    beta[pure, ] <- (1 - anchor.purity) / (K - 1)
    beta[cbind(which(pure), ceiling(within[pure] / anchor))] <- anchor.purity
  }
  s <- exp(stats::rnorm(nC, mean = mean(log(amplitude)),
                        sd = diff(log(amplitude)) / 4))
  phase <- if (phase.sd > 0) stats::rnorm(nC, sd = phase.sd) else rep(0, nC)

  ## Observations, enumerated only where a clone could have been seen.
  oc <- rep(seq_len(nC), times = vapply(gi, function(g) sum(smp.group == groups[g]), integer(1L)))
  os <- unlist(lapply(gi, function(g) which(smp.group == groups[g])), use.names = FALSE)
  tt <- smp.time[os] + phase[oc]
  bmat <- .evalTrueBasis(bspec, tt)
  mu <- s[oc] * rowSums(beta[oc, , drop = FALSE] * bmat)
  y <- stats::rnbinom(length(mu), size = theta, mu = smp.depth[os] * mu)

  long <- data.frame(
    sample = samples[os],
    clone = clone.id[oc],
    count = y,
    stringsAsFactors = FALSE
  )
  meta <- data.frame(
    row.names = samples,
    time = smp.time,
    depth = smp.depth,
    group = smp.group,
    condition = condition[match(smp.group, groups)],
    stringsAsFactors = FALSE
  )

  tr <- combineTrajectories(
    long,
    clone.key = cloneKey("exact", clone.call = "clone", scope.by = "group"),
    time.by = "time",
    sample.meta = meta,
    sample.by = "sample",
    depth.by = "depth",
    group.by = "group",
    count.by = "count",
    min.timepoints = min.timepoints
  )

  ## Truth is subset by row name, never re-derived, so a change to the
  ## filter cannot silently misalign it.
  full.key <- paste0(clone.group, "|", clone.id)
  idx <- match(rownames(tr), full.key)
  if (anyNA(idx)) {
    cli::cli_abort("Internal: {sum(is.na(idx))} fitted clone{?s} absent from the simulated truth.")
  }
  grid <- seq(min(times), max(times), length.out = 200L)
  S4Vectors::metadata(tr)$truth <- list(
    basisSpec = bspec,
    grid = grid,
    b = .evalTrueBasis(bspec, grid),
    bAtSample = .evalTrueBasis(bspec, as.numeric(SummarizedExperiment::colData(tr)$time)),
    beta = beta[idx, , drop = FALSE],
    scale = s[idx],
    phase = phase[idx],
    group = clone.group[idx],
    theta = theta,
    anchor = anchor,
    anchorPurity = anchor.purity,
    w = w,
    condition = stats::setNames(condition, groups),
    conditionEffect = condition.effect,
    seed = as.integer(seed)
  )
  rownames(S4Vectors::metadata(tr)$truth$beta) <- rownames(tr)
  tr
}

#' Parameters of the simulation truth basis
#'
#' Stored as numbers, never a closure, for the same reason
#' [SternaFit-class] stores a basis specification.
#'
#' @param K Number of components.
#' @param range Observed time range.
#' @param type `"beta"` or `"monotone"`.
#' @return A list with `type`, `range` and a `par` matrix.
#' @keywords internal
.trueBasisSpec <- function(K, range, type) {
  if (identical(type, "beta")) {
    m <- if (K == 1L) 0.5 else (seq_len(K) - 1L) / (K - 1L)
    cc <- 8
    a <- m * (cc - 2) + 1
    par <- cbind(a = a, b = cc - a)
  } else {
    ## Alternating rises and falls, with midpoints spread over the range.
    mid <- (seq_len(K) - 0.5) / K
    par <- cbind(mid = mid, dir = ifelse(seq_len(K) %% 2L == 1L, 1, -1))
  }
  list(type = type, range = range, par = par)
}

#' Evaluate the simulation truth basis
#'
#' Scaled so each component peaks at 1 over the observed range, which is the
#' identifiability convention the `sterna` engine imposes, so that recovered
#' and true bases are directly comparable.
#'
#' @param spec From [.trueBasisSpec()].
#' @param times Times at which to evaluate.
#' @return A matrix with one column per component.
#' @keywords internal
.evalTrueBasis <- function(spec, times) {
  u <- (times - spec$range[1L]) / diff(spec$range)
  u <- pmin(pmax(u, 0), 1)
  K <- nrow(spec$par)
  out <- vapply(seq_len(K), function(k) {
    if (identical(spec$type, "beta")) {
      a <- spec$par[k, "a"]
      b <- spec$par[k, "b"]
      v <- stats::dbeta(u, a, b)
      peak <- stats::dbeta((a - 1) / (a + b - 2), a, b)
    } else {
      mid <- spec$par[k, "mid"]
      dir <- spec$par[k, "dir"]
      v <- stats::plogis(dir * (u - mid) * 12)
      ## A rise peaks at u = 1 and a fall at u = 0.
      peak <- stats::plogis(if (dir > 0) (1 - mid) * 12 else mid * 12)
    }
    v / peak
  }, numeric(length(u)))
  dim(out) <- c(length(u), K)
  colnames(out) <- paste0("b", seq_len(K))
  out
}

#' Set the RNG for a simulation and record what to put back
#'
#' @param seed The seed.
#' @return The previous RNG state, or `NULL`.
#' @keywords internal
.withSeed <- function(seed) {
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed)) {
    cli::cli_abort("{.arg seed} must be a single number.")
  }
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv())
  }
  set.seed(as.integer(seed))
  old
}

#' Put back the RNG state a simulation replaced
#'
#' @param old From [.withSeed()].
#' @return `invisible(NULL)`.
#' @keywords internal
.restoreSeed <- function(old) {
  if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", old, envir = globalenv())
  }
  invisible(NULL)
}
