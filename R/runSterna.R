#' Fit a shared continuous-time basis decomposition
#'
#' Decomposes every clone's frequency trajectory into a small library of
#' basis functions of continuous time that are shared across all clones,
#' with per-clone weights on the simplex and a per-clone amplitude:
#' \deqn{\mu_i(t) = s_i \sum_{k=1}^{K} \beta_{ik} b_k(t).}
#'
#' @section Why `lambda` and `seed` have no defaults:
#' A factorization of this kind is permutation-invariant and only weakly
#' identified, so an unseeded fit is not a result: the same data and the
#' same settings must give the same answer or nothing can be cited. The
#' smoothing weight is the same class of problem. A basis fitted at one
#' `lambda` and a basis fitted at another are different estimates, and a
#' value chosen silently would be a value chosen by this package rather
#' than by evidence. Choose it on held-out groups and say what you chose.
#'
#' @param x A [TrajectorySet-class] from [combineTrajectories()].
#' @param n.basis Number of shared components, `K`.
#' @param lambda Weight on the difference penalty applied to the log spline
#'   coefficients. No default; see above. The faithful engine has no
#'   penalty, so supplying one there is an error rather than a no-op.
#' @param seed Integer seed for the initial values. No default; see above.
#' @section Annotated subsets:
#' `subset.by` names a per-clone annotation and fits each of its levels
#' separately, which is the published treatment of an annotated subset.
#' The result is a list of fits, one per level, and **the components of
#' two of those fits are not the same components**. Each level gets its
#' own basis, its own canonical ordering and its own scale, so "component
#' 2" in one level and "component 2" in another are two unrelated
#' answers. Compare them with [mergeError()]'s sibling
#' `immSterna:::.matchBases()`, by correlation, never by label.
#'
#' The joint alternative is to leave `subset.by` alone and carry the
#' annotation through [combineTrajectories()]'s `annotation.by`, which
#' fits one shared basis across every level. That is the comparison worth
#' making, and it is the reason both paths exist: a difference between
#' levels under a shared basis is a difference in weights, while a
#' difference between separate fits is a difference in weights and basis
#' together, with no way to tell which moved.
#'
#' @param engine Either `"sterna"` or `"decomptcr"`.
#' @param subset.by Name of a `rowData` column of `x`, or a vector of one
#'   level per clone. `NULL` fits every clone together. See above.
#' @param control Output of [sternaControl()] or [decomptcrControl()],
#'   matching `engine`. `NULL` takes that engine's defaults. This is where
#'   the observation model is chosen: `sternaControl(likelihood =
#'   "beta-binomial")` models the count as drawn out of the sample's
#'   depth instead of using the depth as an offset. See [sternaControl()]
#'   for the four measured reasons the negative binomial is the default,
#'   and for which downstream functions refuse a beta-binomial fit.
#' @return A [SternaFit-class], or with `subset.by` a named list of them
#'   of class `SternaFitList`, one per level in sorted order.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' fit
#' @export
runSterna <- function(x,
                      n.basis,
                      lambda,
                      seed,
                      engine = c("sterna", "decomptcr"),
                      subset.by = NULL,
                      control = NULL) {
  engine <- match.arg(engine)
  if (!is(x, "TrajectorySet")) {
    cli::cli_abort("{.arg x} must be a {.cls TrajectorySet}, not {.cls {class(x)}}.")
  }
  if (missing(seed)) {
    cli::cli_abort(c(
      "{.arg seed} has no default and must be supplied.",
      i = "The decomposition is only weakly identified, so an unseeded fit
           is not reproducible and is not a result."
    ))
  }
  if (identical(engine, "sterna") && missing(lambda)) {
    cli::cli_abort(c(
      "{.arg lambda} has no default and must be supplied.",
      i = "A basis fitted at one penalty weight and a basis fitted at
           another are different estimates, so this package will not pick
           one for you."
    ))
  }
  if (identical(engine, "decomptcr") && !missing(lambda)) {
    cli::cli_abort(c(
      "{.arg lambda} does not apply to {.val decomptcr}.",
      i = "The published model has no penalty on its basis, only a normal
           prior on the network weights. Accepting the argument and
           ignoring it would hide that."
    ))
  }
  want <- paste0(engine, "Control")
  if (is.null(control)) {
    control <- switch(engine, sterna = sternaControl(),
                      decomptcr = decomptcrControl())
  }
  if (!inherits(control, want)) {
    cli::cli_abort(c(
      "{.arg control} must come from {.fn {want}} for {.arg engine} {.val {engine}}.",
      x = "Got {.cls {class(control)}}.",
      i = "The two engines share no settings."
    ))
  }
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
      !is.finite(seed) || seed != round(seed)) {
    cli::cli_abort("{.arg seed} must be a single whole number, not {.val {seed}}.")
  }

  one <- function(z) {
    switch(engine,
      sterna = .fitSterna(z, n.basis, lambda, seed, control),
      decomptcr = .fitDecomptcr(z, n.basis, seed, control)
    )
  }
  if (is.null(subset.by)) return(one(x))

  lv <- .subsetLevels(x, subset.by)
  cli::cli_inform(c(
    "i" = "Fitting {length(levels(lv))} level{?s} of {.arg subset.by}
           separately: {.val {levels(lv)}}.",
    "!" = "Each level gets its own basis, so a component in one is not
           the component with the same name in another. Compare by
           correlation."
  ))
  out <- lapply(levels(lv), function(l) one(x[lv == l, ]))
  names(out) <- levels(lv)
  ## A label, not the argument. `subset.by` may be a vector of one level
  ## per clone, and printing that renders a few hundred clone annotations
  ## where a split name belongs.
  structure(out, class = "SternaFitList", subset.by = subset.by,
            subset.label = if (is.character(subset.by) &&
                               length(subset.by) == 1L) {
              subset.by
            } else {
              sprintf("a supplied vector of %d level%s", nlevels(lv),
                      if (nlevels(lv) == 1L) "" else "s")
            })
}

#' Resolve the subset annotation of each clone
#'
#' @param x A [TrajectorySet-class].
#' @param subset.by A `rowData` column name or a vector of one level per
#'   clone.
#' @return A factor, one level per clone, with empty levels dropped.
#' @keywords internal
.subsetLevels <- function(x, subset.by) {
  if (is.character(subset.by) && length(subset.by) == 1L) {
    rd <- SummarizedExperiment::rowData(x)
    if (!subset.by %in% colnames(rd)) {
      cli::cli_abort(c(
        "Column {.field {subset.by}}, named by {.arg subset.by}, is not in
         {.fn rowData}.",
        i = "Available: {.val {colnames(rd)}}.",
        x = "No alias is tried and no column is inferred."
      ))
    }
    v <- .asPlain(rd[[subset.by]], subset.by)
  } else {
    if (length(subset.by) != nrow(x)) {
      cli::cli_abort(c(
        "{.arg subset.by} has length {.val {length(subset.by)}} but there
         are {.val {nrow(x)}} clone{?s}.",
        i = "Supply one level per clone, or the name of a {.fn rowData}
             column."
      ))
    }
    v <- .asPlain(subset.by, "subset.by")
  }
  if (anyNA(v)) {
    cli::cli_abort(c(
      "{.arg subset.by} holds {sum(is.na(v))} missing value{?s}.",
      i = "A clone with no annotation belongs to no level. Drop those
           clones, or give the level a name."
    ))
  }
  f <- factor(as.character(v))
  n <- table(f)
  if (length(n) < 2L) {
    cli::cli_abort(c(
      "{.arg subset.by} has only the level {.val {levels(f)}}.",
      i = "Separate fits per level and one fit over everything are then
           the same thing. Leave {.arg subset.by} out."
    ))
  }
  if (any(n < 2L)) {
    cli::cli_abort(c(
      "Level{?s} {.val {names(n)[n < 2L]}} ha{?s/ve} fewer than two
       clones.",
      i = "A shared basis estimated from one clone is that clone's
           trajectory, not a shared anything."
    ))
  }
  f
}

#' Print separate fits, one per level of an annotation
#'
#' Its own help page rather than `@rdname runSterna`, deliberately. roxygen
#' keeps only the last `@param x` when two blocks share an Rd, so documenting
#' this method's `x` there replaced `runSterna()`'s own, and `?runSterna` told
#' the reader the first argument of the package's headline function was a list
#' of fits. `R CMD check` is clean either way, because there is still exactly
#' one `\item{x}`.
#'
#' @param x A `SternaFitList` from [runSterna()] with `subset.by`.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' tr <- simulateTrajectories(n.group = 4, n.clone = 10, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' SummarizedExperiment::rowData(tr)$drtc <-
#'   rep(c("in", "out"), length.out = nrow(tr))
#' print(runSterna(tr, n.basis = 2, lambda = 1, seed = 1,
#'                 subset.by = "drtc"))
#' @export
print.SternaFitList <- function(x, ...) {
  cli::cli_h3("{.cls SternaFitList}, {length(x)} separate fit{?s}")
  cli::cli_inform(c(
    "*" = "split by {.val {attr(x, 'subset.label')}}",
    "!" = "one basis per level, so components are not comparable by name"
  ))
  for (nm in names(x)) {
    f <- x[[nm]]
    cli::cli_inform(c("*" = "{.strong {nm}}: {nrow(f@beta)} clone{?s},
                             {f@K} component{?s}, peak time{?s}
                             {.val {signif(f@timeMap$peak, 4)}}"))
  }
  invisible(x)
}
