#' @importFrom stats wilcox.test p.adjust median
NULL

#' Test whether a component's weights differ between conditions
#'
#' @param x A [SternaFit-class].
#' @param condition Either the name of a column of `rowData` or `colData`
#'   holding the condition, or a named vector indexed by the levels of
#'   `nest.by`. A column must be constant within each nesting unit, and a
#'   `colData` column is only usable when `nest.by` is the observable
#'   block, since that is what maps a sample to a unit.
#' @param nest.by Either the name of a `rowData` column giving each
#'   clone's nesting unit, or a vector of one unit per clone. No default;
#'   see above. Taking a vector is what lets the level of this test be
#'   measured on weights generated directly, without a fit in the way.
#' @param method `"permutation"` permutes the condition label across
#'   nesting units. `"summary"` is a Mann-Whitney on unit-level
#'   aggregates. `"mixed"` fits a linear mixed model with the unit as a
#'   random effect and tests the condition by likelihood ratio.
#'   `"clone"` treats every clone as an independent observation.
#' @param seed Seed for the permutation. Required for
#'   `method = "permutation"`.
#' @param n.perm Permutations per comparison.
#' @param aggregate How to collapse a unit's clones for the unit-level
#'   methods.
#' @param alternative `"two.sided"` compares unordered pairs.
#'   `"greater"` and `"less"` compare every ordered pair, which doubles
#'   the number of tests before correction.
#' @param adjust Multiplicity correction passed to [stats::p.adjust()].
#' @return A `data.frame` with one row per component and comparison,
#'   carrying `method_version`.
#'
#'   `statistic` is not comparable across methods. `"permutation"` reports
#'   `mean(group1) - mean(group2)` of the unit-level aggregates, which is
#'   signed. `"summary"` reports the Wilcoxon `W`, which runs from 0 to
#'   `n.unit1 * n.unit2` and is extreme at either end, so its magnitude is
#'   `abs(W - n.unit1 * n.unit2 / 2)` and neither the largest nor the
#'   smallest `W` is the strongest result. `"mixed"` reports a likelihood
#'   ratio. Rank components within one method, and read a direction only
#'   from `"permutation"`.
#' @examples
#' tr <- simulateTrajectories(n.group = 6, n.clone = 10, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1,
#'                            condition = rep(c("a", "b"), each = 3))
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' testEnrichment(fit, condition = "condition", nest.by = ".block",
#'                seed = 1, n.perm = 199)
#' @export
testEnrichment <- function(x,
                           condition,
                           nest.by,
                           method = c("permutation", "summary", "mixed", "clone"),
                           seed,
                           n.perm = 1999L,
                           aggregate = c("mean", "median"),
                           alternative = c("two.sided", "greater", "less"),
                           adjust = "BH") {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  method <- match.arg(method)
  aggregate <- match.arg(aggregate)
  alternative <- match.arg(alternative)
  if (missing(nest.by)) {
    cli::cli_abort(c(
      "{.arg nest.by} has no default and must be supplied.",
      i = "Clones are nested in subjects and share a trajectory by
           construction."
    ))
  }
  if (missing(condition)) {
    cli::cli_abort("{.arg condition} must be supplied.")
  }
  if (identical(method, "permutation") && missing(seed)) {
    cli::cli_abort(c(
      "{.arg seed} has no default and must be supplied for a permutation test.",
      i = "A p-value from an unseeded permutation cannot be reproduced."
    ))
  }
  n.perm <- .oneCount(n.perm, "n.perm")

  unit <- .enrichmentUnit(x, nest.by)
  cond <- .enrichmentCondition(x, condition, unit, nest.by)
  beta <- x@beta
  comp <- colnames(beta)
  if (is.null(comp)) comp <- paste0("b", seq_len(ncol(beta)))

  lev <- sort(unique(cond))
  if (length(lev) < 2L) {
    cli::cli_abort(c(
      "{.arg condition} has only the level {.val {lev}}.",
      i = "There is nothing to compare."
    ))
  }
  pairs <- if (identical(alternative, "two.sided")) {
    utils::combn(lev, 2L, simplify = FALSE)
  } else {
    unlist(lapply(lev, function(a) lapply(setdiff(lev, a), function(b) c(a, b))),
           recursive = FALSE)
  }

  if (identical(method, "clone")) {
    cli::cli_warn(c(
      "{.val clone} treats every clone as an independent observation.",
      x = "Measured on a pure null with clones nested in subjects, this
           rejects at {.val 0.873} against a nominal {.val 0.05}.",
      i = "It is here so a published result can be reproduced, not so a
           new one can be produced. Use {.val permutation}."
    ))
  }

  agg <- if (identical(aggregate, "mean")) colMeans else {
    function(m) apply(m, 2L, median)
  }
  unit.lev <- sort(unique(unit))
  by.unit <- vapply(unit.lev, function(u) agg(beta[unit == u, , drop = FALSE]),
                    numeric(ncol(beta)))
  by.unit <- matrix(by.unit, nrow = ncol(beta),
                    dimnames = list(comp, unit.lev))
  unit.cond <- cond[unit.lev]

  old <- if (identical(method, "permutation")) .withSeed(seed) else NULL
  if (identical(method, "permutation")) on.exit(.restoreSeed(old), add = TRUE)

  rows <- lapply(pairs, function(pr) {
    lapply(seq_along(comp), function(k) {
      .enrichmentOne(method, pr, k, comp[k], beta, unit, cond,
                     by.unit, unit.cond, alternative, n.perm)
    })
  })
  out <- do.call(rbind, lapply(unlist(rows, recursive = FALSE), as.data.frame))
  out$p.adjusted <- p.adjust(out$p.value, method = adjust)
  rownames(out) <- NULL
  out <- .stamp(out, paste0("test.", method))
  attr(out, "n.unit") <- length(unit.lev)
  attr(out, "n.clone") <- nrow(beta)
  attr(out, "adjust") <- adjust
  out
}

#' One component, one comparison
#'
#' @param method,alternative,n.perm As in [testEnrichment()].
#' @param pr The two condition levels being compared.
#' @param k Component index.
#' @param name Component name.
#' @param beta Clone by component weights.
#' @param unit Nesting unit per clone.
#' @param cond Condition per unit, named.
#' @param by.unit Component by unit aggregates.
#' @param unit.cond Condition per unit, in the column order of `by.unit`.
#' @return A one-row list.
#' @keywords internal
.enrichmentOne <- function(method, pr, k, name, beta, unit, cond, by.unit,
                           unit.cond, alternative, n.perm) {
  keep.u <- unit.cond %in% pr
  u <- by.unit[k, keep.u]
  g <- unit.cond[keep.u]
  n1 <- sum(g == pr[1L])
  n2 <- sum(g == pr[2L])

  res <- switch(method,
    summary = {
      ## reason: ties in aggregated weights make the exact Wilcoxon improbable
      tt <- suppressWarnings(wilcox.test(u[g == pr[1L]], u[g == pr[2L]],
                                         alternative = alternative))
      list(statistic = unname(tt$statistic), p.value = tt$p.value)
    },
    permutation = {
      stat <- function(z) mean(z[g == pr[1L]]) - mean(z[g == pr[2L]])
      obs <- stat(u)
      ## The label is permuted across UNITS
      null <- vapply(seq_len(n.perm), function(i) {
        gp <- sample(g)
        mean(u[gp == pr[1L]]) - mean(u[gp == pr[2L]])
      }, numeric(1L))
      extreme <- switch(alternative,
        two.sided = abs(null) >= abs(obs) - 1e-12,
        greater = null >= obs - 1e-12,
        less = null <= obs + 1e-12
      )
      list(statistic = obs, p.value = (1 + sum(extreme)) / (1 + n.perm))
    },
    clone = {
      keep.c <- unit %in% names(cond)[cond %in% pr]
      cc <- cond[unit[keep.c]]
      w <- beta[keep.c, k]
      ## reason: ties in the weights make the exact Wilcoxon impossible,
      ## and the normal approximation it falls back to is the intended
      ## behavior here, not a problem to hide.
      tt <- suppressWarnings(wilcox.test(w[cc == pr[1L]], w[cc == pr[2L]],
                                         alternative = alternative))
      list(statistic = unname(tt$statistic), p.value = tt$p.value)
    },
    mixed = .enrichmentMixed(pr, k, beta, unit, cond, alternative)
  )

  c(list(component = name, group1 = pr[1L], group2 = pr[2L]), res,
    list(n.unit1 = n1, n.unit2 = n2))
}

#' A linear mixed model with the nesting unit as a random effect
#'
#' Tested by likelihood ratio against the model without the condition.
#' The chi-square reference distribution is anti-conservative with few
#' units, which is why the permutation test is the default and why the
#' null simulation measures this one too rather than assuming it.
#'
#' @inheritParams .enrichmentOne
#' @return A list with `statistic` and `p.value`.
#' @keywords internal
.enrichmentMixed <- function(pr, k, beta, unit, cond, alternative) {
  .needs("lme4", "fit a mixed model for enrichment")
  if (!identical(alternative, "two.sided")) {
    cli::cli_abort(c(
      "{.val mixed} only tests two-sided.",
      i = "A likelihood ratio has no direction. Use {.val permutation} for
           a one-sided test."
    ))
  }
  keep <- unit %in% names(cond)[cond %in% pr]
  d <- data.frame(w = beta[keep, k], g = factor(cond[unit[keep]], levels = pr),
                  u = factor(unit[keep]))
  ## reason: lme4 warns about singular fits when a unit's clones are
  ## identical, which is information the returned statistic already
  ## carries and which would otherwise drown the whole table.
  f1 <- suppressMessages(suppressWarnings(
    lme4::lmer(w ~ g + (1 | u), data = d, REML = FALSE)))
  f0 <- suppressMessages(suppressWarnings(
    lme4::lmer(w ~ 1 + (1 | u), data = d, REML = FALSE)))
  lr <- 2 * (as.numeric(stats::logLik(f1)) - as.numeric(stats::logLik(f0)))
  list(statistic = lr, p.value = stats::pchisq(lr, df = 1L, lower.tail = FALSE))
}

#' Resolve the nesting unit of each clone
#'
#' @param x A [SternaFit-class].
#' @param nest.by Column name, or a vector of one unit per clone.
#' @param arg Name of the caller's own argument. Used in every message, so
#'   a failure names the argument the caller passed rather than the one
#'   this helper happens to call it.
#' @return A character vector, one per clone, named by clone.
#' @keywords internal
.enrichmentUnit <- function(x, nest.by, arg = "nest.by") {
  if (!is.character(nest.by) || length(nest.by) != 1L) {
    if (length(nest.by) != nrow(x@beta)) {
      cli::cli_abort(c(
        "{.arg {arg}} has length {.val {length(nest.by)}} but there are
         {.val {nrow(x@beta)}} clone{?s}.",
        i = "Supply one {.arg {arg}} value per clone, or the name of a
             {.fn rowData} column."
      ))
    }
    u <- as.character(.asPlain(nest.by, arg))
    if (anyNA(u)) {
      cli::cli_abort("{.arg {arg}} holds {sum(is.na(u))} missing value{?s}.")
    }
    return(stats::setNames(u, rownames(x@beta)))
  }
  nest.by <- .oneName(nest.by, arg)
  if (is.null(x@data)) {
    cli::cli_abort(c(
      "{.arg {arg}} names a column, but this fit carries no data.",
      i = "Supply one unit per clone instead."
    ))
  }
  rd <- SummarizedExperiment::rowData(x@data)
  if (!nest.by %in% colnames(rd)) {
    cli::cli_abort(c(
      "Column {.field {nest.by}}, named by {.arg {arg}}, is not in {.fn rowData}.",
      i = "Available: {.val {colnames(rd)}}.",
      x = "No alias is tried and no column is inferred."
    ))
  }
  u <- as.character(.asPlain(rd[[nest.by]], nest.by))
  if (anyNA(u)) {
    cli::cli_abort("Column {.field {nest.by}} holds {sum(is.na(u))} missing value{?s}.")
  }
  stats::setNames(u, rownames(x@beta))
}

#' Resolve the condition of each nesting unit
#'
#' @param x A [SternaFit-class].
#' @param condition A column name or a named vector.
#' @param unit Output of [.enrichmentUnit()].
#' @param nest.by Column name used for the unit.
#' @return A character vector, one per unit level, named by unit.
#' @keywords internal
.enrichmentCondition <- function(x, condition, unit, nest.by) {
  lev <- sort(unique(unit))
  if (!is.character(condition) || length(condition) != 1L) {
    v <- condition
    if (is.null(names(v))) {
      cli::cli_abort(c(
        "{.arg condition} must be a column name or a named vector.",
        i = "A vector has to be named by the levels of {.arg nest.by} so
             that it cannot be silently misaligned."
      ))
    }
    miss <- setdiff(lev, names(v))
    if (length(miss)) {
      cli::cli_abort(c(
        "{length(miss)} nesting unit{?s} {?is/are} absent from {.arg condition}.",
        x = "Missing: {.val {utils::head(miss, 5)}}."
      ))
    }
    return(stats::setNames(as.character(.asPlain(v[lev], "condition")), lev))
  }

  if (!is(x@data, "TrajectorySet")) {
    cli::cli_abort(c(
      "{.arg condition} is a column name but the fit carries no data to
       look it up in.",
      i = "Pass {.arg condition} as a vector named by the levels of
           {.arg nest.by}."
    ))
  }
  rd <- SummarizedExperiment::rowData(x@data)
  cd <- SummarizedExperiment::colData(x@data)
  in.row <- condition %in% colnames(rd)
  in.col <- condition %in% colnames(cd)
  if (!in.row && !in.col) {
    cli::cli_abort(c(
      "Column {.field {condition}}, named by {.arg condition}, was not found.",
      i = "Searched {.fn rowData} and {.fn colData} of the fitted data.",
      x = "No alias is tried and no column is inferred."
    ))
  }

  if (in.row) {
    v <- as.character(.asPlain(rd[[condition]], condition))[
      match(rownames(x@beta), rownames(rd))]
  } else {
    if (!identical(nest.by, x@data@blockVar)) {
      cli::cli_abort(c(
        "{.field {condition}} is a {.fn colData} column, so it describes samples.",
        x = "{.arg nest.by} is {.field {nest.by}}, not the observable block
             {.field {x@data@blockVar}}, so there is no mapping from a
             sample to a nesting unit.",
        i = "Pass {.arg condition} as a vector named by
             {.field {nest.by}} instead."
      ))
    }
    sb <- as.character(cd[[x@data@blockVar]])
    cv <- as.character(.asPlain(cd[[condition]], condition))
    tab <- tapply(cv, sb, function(z) unique(z))
    bad <- names(tab)[lengths(tab) > 1L]
    if (length(bad)) {
      cli::cli_abort(c(
        "{.field {condition}} is not constant within {length(bad)} block{?s}.",
        x = "For example {.val {utils::head(bad, 3)}}.",
        i = "A condition that varies within a nesting unit is not a
             property of that unit, so it cannot be tested at unit level."
      ))
    }
    return(stats::setNames(unlist(tab[lev], use.names = FALSE), lev))
  }

  tab <- tapply(v, unit, function(z) unique(z))
  bad <- names(tab)[lengths(tab) > 1L]
  if (length(bad)) {
    cli::cli_abort(c(
      "{.field {condition}} is not constant within {length(bad)} nesting unit{?s}.",
      x = "For example {.val {utils::head(bad, 3)}}.",
      i = "A condition that varies within a unit is not a property of that
           unit, so it cannot be tested at unit level."
    ))
  }
  stats::setNames(unlist(tab[lev], use.names = FALSE), lev)
}
