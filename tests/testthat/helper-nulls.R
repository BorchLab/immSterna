## Machinery for the null simulations.
##
## The level of a test statistic is a property of the statistic, not of
## the fit that produced the weights it runs on. So the nesting null
## generates weights directly and never fits anything: that isolates what
## is being measured and makes 400 replicates cheap. The structure nulls
## do fit, because what they check is whether the fit invents structure.

#' A minimal fit carrying nothing but weights
#'
#' `testEnrichment()` takes `nest.by` and `condition` as vectors as well as
#' column names, which is what makes this possible.
.nullFit <- function(beta) {
  K <- ncol(beta)
  colnames(beta) <- paste0("b", seq_len(K))
  rownames(beta) <- paste0("c", seq_len(nrow(beta)))
  methods::new("SternaFit",
    engine = "sterna", methodVersion = "sterna.fit/1", config = list(),
    basisSpec = list(), basisPar = matrix(0, K, 1L), beta = beta,
    scale = rep(1, nrow(beta)), dispersion = 1, K = K, timeMap = list(),
    convergence = list(), seed = 1L, sdreport = NULL, data = NULL,
    provenance = list())
}

#' Weights under the nesting null
#'
#' Real between-unit variation in mean shape, clones drawn around their
#' own unit's mean, and the condition label assigned to units at random.
#' Every rejection is therefore a false positive, and the only thing that
#' differs between the tests below is whether they notice the nesting.
#'
#' @param n.unit Nesting units.
#' @param n.clone Clones per unit.
#' @param K Components.
#' @param unit.sd Between-unit spread of the mean shape, on the logit
#'   scale. Zero would remove the nesting and make the null trivial.
#' @param conc Within-unit concentration. Larger means clones hug their
#'   unit's mean more closely.
.nullNesting <- function(n.unit, n.clone, K = 3L, unit.sd = 1, conc = 20) {
  eta <- matrix(stats::rnorm(n.unit * K, sd = unit.sd), n.unit, K)
  eta[, K] <- 0
  w <- exp(eta - apply(eta, 1L, max))
  w <- w / rowSums(w)
  unit <- rep(seq_len(n.unit), each = n.clone)
  g <- matrix(stats::rgamma(length(unit) * K, shape = conc * w[unit, ]),
              ncol = K)
  beta <- g / rowSums(g)
  cond <- stats::setNames(
    sample(rep(c("a", "b"), length.out = n.unit)),
    paste0("s", seq_len(n.unit))
  )
  list(beta = beta, unit = paste0("s", unit), cond = cond)
}

#' Rejection rates of one method over replicates
#'
#' Two numbers, and conflating them is easy. `per.test` is the fraction of
#' individual component comparisons called, which is the level of the
#' statistic and the thing to compare against `alpha`. `family` is the
#' fraction of replicates in which *any* component was called on the
#' adjusted p-values, which is what a reader of the table experiences. At
#' K components the second is near `1 - (1 - alpha)^K` even when the first
#' is exactly right, so a family-wise number is not evidence of a broken
#' test.
#'
#' @param method Passed to `testEnrichment()`.
#' @param n.rep Replicates.
#' @param alpha Nominal level.
#' @param n.perm Permutations, when relevant.
#' @param seed Seed for the whole run.
#' @param ... Passed to `.nullNesting()`.
#' @return A list with `per.test` and `family`.
.nullRate <- function(method, n.rep, alpha = 0.05, n.perm = 199L, seed = 1L,
                      ...) {
  res <- withr::with_seed(seed, {
    lapply(seq_len(n.rep), function(i) {
      sim <- .nullNesting(...)
      r <- suppressWarnings(suppressMessages(testEnrichment(
        .nullFit(sim$beta), condition = sim$cond, nest.by = sim$unit,
        method = method, seed = i, n.perm = n.perm
      )))
      ## Every rejection is a false positive, since the label is random.
      list(per = r$p.value <= alpha, fam = any(r$p.adjusted <= alpha))
    })
  })
  list(per.test = mean(unlist(lapply(res, `[[`, "per"))),
       family = mean(vapply(res, `[[`, logical(1L), "fam")))
}

#' Weights with the condition label carrying a real shift
#'
#' The alternative counterpart of [.nullNesting()], and the reason this
#' file can measure power as well as level. Everything about the cohort is
#' the same: real between-unit variation in mean shape, clones drawn
#' around their own unit's mean. Only the label changes, from assigned at
#' random to assigned alongside a shift of `effect` on component 1's logit
#' for the units labeled `"b"`.
#'
#' At `effect = 0` this *is* a null, and that is the point. A power number
#' with nothing to compare it against says nothing: a statistic that
#' rejected everything would report excellent power. So the same generator
#' and the same harness produce both arms, and the measurement is the pair.
#'
#' Its draw order deliberately differs from [.nullNesting()]'s, which
#' takes the label last. Adding the shift needs the label first, and
#' `.nullNesting()`'s rejection rates are on record to three decimals, so
#' they are not disturbed to save eight lines here.
#'
#' **The other components move too, and a test must not say otherwise.**
#' Weights lie on the simplex, so raising component 1 lowers the rest by
#' construction. Measured at 400 replicates of 14 units with `effect = 2`:
#' the per-test rejection rate is 0.86 on the shifted component and 0.60
#' on the other two. An assertion that only the shifted component is
#' called would be asserting against the model.
#'
#' @param n.unit,n.clone,K,unit.sd,conc As in [.nullNesting()].
#' @param effect Added to component 1's logit for the `"b"` units. On the
#'   same scale as `condition.effect` in [simulateTrajectories()], which
#'   also adds to the logit shape.
#' @return As [.nullNesting()]: `beta`, `unit` and `cond`.
.altNesting <- function(n.unit, n.clone, K = 3L, unit.sd = 1, conc = 20,
                        effect = 0) {
  ## At one component there is no shape to shift: the weight is 1 for
  ## every clone whatever `eta` says, and the shift would land on the
  ## column `eta[, K] <- 0` pins. Silently ignoring the argument would
  ## hand a caller a null cohort while they believed they had an
  ## alternative one, so it is an error instead.
  if (K < 2L && !isTRUE(all.equal(effect, 0))) {
    stop("`effect` has no meaning at one component: the weight is 1 ",
         "whatever `eta` is, so this would return a null cohort.")
  }
  cond <- sample(rep(c("a", "b"), length.out = n.unit))
  z <- as.integer(cond == "b")
  eta <- matrix(stats::rnorm(n.unit * K, sd = unit.sd), n.unit, K)
  eta[, K] <- 0
  eta[, 1L] <- eta[, 1L] + z * effect
  w <- exp(eta - apply(eta, 1L, max))
  w <- w / rowSums(w)
  unit <- rep(seq_len(n.unit), each = n.clone)
  g <- matrix(stats::rgamma(length(unit) * K, shape = conc * w[unit, ]),
              ncol = K)
  beta <- g / rowSums(g)
  list(beta = beta, unit = paste0("s", unit),
       cond = stats::setNames(cond, paste0("s", seq_len(n.unit))))
}

#' Rejection rates under a real shift
#'
#' The power counterpart of [.nullRate()], reporting one more split that
#' has no meaning under a null: `moved` is the per-test rate on the
#' component the shift is on, `other` the rate on the components the
#' simplex drags with it. `family` is as in [.nullRate()], the fraction of
#' replicates calling anything on the adjusted p-values, which is what a
#' reader of the table experiences.
#'
#' `direction` is the fraction of replicates where the statistic for the
#' shifted component is negative. [testEnrichment()] compares the sorted
#' condition levels, so it reports `mean("a") - mean("b")` and the shift is
#' on `"b"`: a test that found the right association with the wrong sign
#' would pass a rate assertion and fail this one.
#'
#' @param method,n.rep,alpha,n.perm,seed As in [.nullRate()].
#' @param ... Passed to [.altNesting()].
#' @return A list with `moved`, `other`, `family` and `direction`.
.altRate <- function(method, n.rep, alpha = 0.05, n.perm = 199L, seed = 1L,
                     ...) {
  res <- withr::with_seed(seed, {
    lapply(seq_len(n.rep), function(i) {
      sim <- .altNesting(...)
      r <- suppressWarnings(suppressMessages(testEnrichment(
        .nullFit(sim$beta), condition = sim$cond, nest.by = sim$unit,
        method = method, seed = i, n.perm = n.perm
      )))
      ## By name, not by position. The row order is an implementation
      ## detail of `testEnrichment()` and asserting on `[1L]` would make
      ## this harness silently measure the wrong component if that order
      ## ever changed. `.nullFit()` names the columns `b1`..`bK`, and the
      ## shift is on the first.
      i <- which(r$component == "b1")
      if (length(i) != 1L) {
        stop("the shifted component is not in the result exactly once")
      }
      list(moved = r$p.value[i] <= alpha, other = r$p.value[-i] <= alpha,
           fam = any(r$p.adjusted <= alpha), sgn = r$statistic[i] < 0)
    })
  })
  list(moved = mean(vapply(res, `[[`, logical(1L), "moved")),
       other = mean(unlist(lapply(res, `[[`, "other"))),
       family = mean(vapply(res, `[[`, logical(1L), "fam")),
       direction = mean(vapply(res, `[[`, logical(1L), "sgn")))
}

#' Counts from one unchanging repertoire, observed at the given depths
#'
#' Nothing happens over time, so any temporal structure a fit reports is
#' manufactured. `declared.depth = FALSE` hands the loader the mean depth
#' for every sample instead of the real one, which is the comparator: a
#' model that does not carry depth sees the deep sample as an expansion.
.nullDepthSet <- function(n.clone, depth, times, theta = 20,
                          declared.depth = TRUE, min.timepoints = 2L) {
  f <- stats::rgamma(n.clone, 0.6)
  f <- f / sum(f)
  ids <- sprintf("c%04d", seq_len(n.clone))
  rows <- do.call(rbind, lapply(seq_along(times), function(ti) {
    data.frame(sample = sprintf("s%d", ti), clone = ids,
               count = stats::rnbinom(n.clone, size = theta,
                                      mu = depth[ti] * f),
               stringsAsFactors = FALSE)
  }))
  meta <- data.frame(
    row.names = sprintf("s%d", seq_along(times)),
    day = times,
    depth = if (declared.depth) depth else rep(mean(depth), length(depth)),
    subject = "A"
  )
  .quiet(combineTrajectories(
    rows, sample.meta = meta,
    clone.key = cloneKey("exact", clone.call = "clone", scope.by = "subject"),
    time.by = "day", sample.by = "sample", depth.by = "depth",
    count.by = "count", group.by = "subject", min.timepoints = min.timepoints
  ))
}

#' A cohort in which nothing happens over time
#'
#' Every clone holds one frequency for the whole follow-up and every
#' sample is sequenced to the same depth, so the only variation is
#' sampling noise.
.nullFlatSet <- function(n.unit, n.clone, times, depth = 3e4, theta = 20) {
  units <- sprintf("s%02d", seq_len(n.unit))
  ids <- sprintf("c%04d", seq_len(n.clone))
  f <- stats::rgamma(n.unit * n.clone, 0.6)
  f <- f / rep(tapply(f, rep(units, each = n.clone), sum), each = n.clone)
  rows <- do.call(rbind, lapply(times, function(t) {
    data.frame(sample = paste0(rep(units, each = n.clone), "_t", t),
               clone = rep(ids, n.unit),
               count = stats::rnbinom(n.unit * n.clone, size = theta,
                                      mu = depth * f),
               stringsAsFactors = FALSE)
  }))
  meta <- data.frame(row.names = unique(rows$sample),
                     day = rep(times, each = n.unit), depth = depth,
                     subject = rep(units, times = length(times)))
  .quiet(combineTrajectories(
    rows, sample.meta = meta,
    clone.key = cloneKey("exact", clone.call = "clone", scope.by = "subject"),
    time.by = "day", sample.by = "sample", depth.by = "depth",
    count.by = "count", group.by = "subject", min.timepoints = 2L
  ))
}

#' How flat a fit's components and per-clone trajectories are
#'
#' On a dense grid rather than at the observed times, so that a basis
#' which oscillates between visits is counted as structure. A user
#' plotting the fit sees the grid, not the four days it was fitted on.
#'
#' Component flatness is only interpretable when the clones actually
#' spread over the simplex. If every clone carries the same weights then
#' only the common mixture is identified, the individual components are
#' free, and this number measures the penalty rather than the data. Read
#' it next to `.nullFlatRun()`'s `collapsed`, never alone.
#'
#' @return A list with the worst per-component `min/max` ratio and the
#'   worst per-clone `max/min` of the fitted mean trajectory.
.nullFlatness <- function(fit, n = 200L) {
  b <- basisCurves(fit, n = n)
  mu <- (fit@scale * fit@beta) %*% t(b)
  list(component = min(apply(b, 2L, function(z) min(z) / max(z))),
       trajectory = max(apply(mu, 1L, function(z) max(z) / min(z))))
}

#' One replicate of the no-structure null
#'
#' Everything N3 needs from one fit, on one data seed, at one `K`. These
#' are kept together because none of them means anything alone. Component
#' flatness is uninterpretable when the weights have collapsed, a
#' gradient of 1e+08 says the fit is somewhere no statistic should be
#' read from, and which of the two optima a run landed in is visible only
#' in the fitted weight prior.
#'
#' @param seed Data seed. The fitting seed is held fixed, so what varies
#'   across replicates is the data and not the optimizer's start.
#' @param K Components to fit.
#' @param n.unit,n.clone Cohort shape, passed to [.nullFlatSet()].
#' @param times Sampling days.
#' @return A one-row `data.frame`.
.nullFlatRun <- function(seed, K, n.unit, n.clone,
                         times = c(0, 30, 90, 180)) {
  set.seed(seed)
  tr <- .nullFlatSet(n.unit, n.clone, times = times)
  fit <- .hush(runSterna(tr, n.basis = K, lambda = 0.1, seed = 1L))
  f <- .nullFlatness(fit)
  cv <- fit@convergence
  data.frame(seed = seed, K = K, n.clone = nrow(fit@beta),
             status = cv$status, gradient = cv$gradient.norm,
             eta.sd = if (K > 1L) unname(cv$prior$eta.sd) else NA_real_,
             spread = cv$collapse$spread,
             collapsed = cv$collapse$collapsed,
             component = f$component, trajectory = f$trajectory)
}

#' The no-structure null over replicate data seeds
#'
#' @param seeds Integer data seeds.
#' @param ... Passed to [.nullFlatRun()].
#' @return A `data.frame`, one row per seed.
.nullFlatRuns <- function(seeds, ...) {
  do.call(rbind, lapply(seeds, .nullFlatRun, ...))
}
