#' @importFrom stats quantile
NULL

#' Assign clones to basis components
#'
#' A fitted weight vector is dense. Every statement of the form "the clones
#' belonging to basis *k*" needs a rule for turning that dense vector into
#' membership, and the rule is a modeling decision.
#'
#' @section The three rules, and which of them is a partition:
#' `"dominant"` gives each clone to its largest component. One row per
#' clone, every clone assigned exactly once. It is the only one of the
#' three that partitions the clones.
#'
#' `"knee"` reproduces the published step. For each component separately it
#' sorts that component's weights across clones, finds the elbow with the
#' `kneed` algorithm at the published settings, and keeps the clones
#' strictly above it. Each component gets its own cutoff, so a clone can
#' belong to several groups or to none, and the group sizes do not sum to
#' the number of clones.
#'
#' `"quantile"` is the same shape of rule with the cutoff stated rather
#' than inferred: the `q`-quantile of each component's weights.
#'
#' @section Why `"posterior"` has no threshold to choose:
#' `"knee"` reads a cutoff off the shape of the weight column itself and
#' `"quantile"` takes one from the caller, so both answer "which clones
#' are high on this component relative to the others in this fit". Change
#' the cohort and the cutoff moves, even for clones whose own data did
#' not.
#'
#' `"posterior"` asks a different question: is this clone's use of this
#' component more than an even share, given how well its own counts pin
#' the weight down. The comparison point is \eqn{1/K}, the weight a clone
#' would carry if it used every component equally, and the decision is
#' whether the lower bound of the clone's interval clears it. So the
#' threshold is fixed by `K` rather than fitted, a clone with six sparse
#' observations has to clear it by more than a clone with six dense ones,
#' and the rule has a stated one-sided error rate of
#' \eqn{(1 - \mathrm{level})/2} per clone and component.
#'
#' It needs a converged `sterna` fit, because it needs the intervals. See
#' [cloneWeights()] for what those are conditional on, and for their
#' measured coverage, which is a little under nominal.
#'
#' @param x A [SternaFit-class].
#' @param method `"dominant"`, `"knee"`, `"quantile"` or `"posterior"`.
#' @param level Interval level for `method = "posterior"`. Unused
#'   otherwise.
#' @param q Quantile for `method = "quantile"`. No default: an unstated
#'   threshold is the thing this function exists to avoid.
#' @param S Sensitivity passed to the elbow finder. The published value
#'   is 10.
#' @param polynomial.degree Degree of the elbow finder's smoothing fit. The
#'   published value is 4.
#' @return A `data.frame` with one row per assignment, carrying `clone`,
#'   `component`, `weight` and `method_version`, with the per-component
#'   `cutoff` and the `multiplicity` as attributes.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' head(assignClones(fit, method = "dominant"))
#' head(assignClones(fit, method = "posterior"))
#' @export
assignClones <- function(x,
                         method = c("dominant", "knee", "quantile", "posterior"),
                         q = NULL,
                         S = 10,
                         polynomial.degree = 4L,
                         level = 0.95) {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  method <- match.arg(method)
  beta <- x@beta
  nm <- colnames(beta)
  if (is.null(nm)) nm <- paste0("b", seq_len(ncol(beta)))
  clone <- rownames(beta)
  if (is.null(clone)) clone <- as.character(seq_len(nrow(beta)))

  if (identical(method, "dominant")) {
    ## Ties go to the first component
    k <- apply(beta, 1L, which.max)
    out <- data.frame(clone = clone, component = nm[k],
                      weight = beta[cbind(seq_along(k), k)],
                      stringsAsFactors = FALSE)
    cut <- stats::setNames(rep(NA_real_, ncol(beta)), nm)
    mult <- 1
  } else {
    if (identical(method, "posterior")) {
      if (ncol(beta) < 2L) {
        cli::cli_abort(c(
          "{.val posterior} needs more than one component.",
          x = "The cutoff is {.val 1}/K, which at one component is
               {.val 1}, and no weight can exceed its own upper limit.",
          i = "At one component every clone uses it entirely, so there is
               nothing to assign. Use {.code method = \"dominant\"}."
        ))
      }
      ci <- .cloneWeightIntervals(x, level)
      cut <- rep(1 / ncol(beta), ncol(beta))
      why <- character(0L)
    } else if (identical(method, "quantile")) {
      if (is.null(q) || length(q) != 1L || !is.numeric(q) || !is.finite(q) ||
          q <= 0 || q >= 1) {
        cli::cli_abort(c(
          "{.arg q} must be one number strictly between 0 and 1.",
          i = "It has no default."
        ))
      }
      cut <- apply(beta, 2L, quantile, probs = q, names = FALSE)
      why <- character(0L)
    } else {
      found <- lapply(seq_len(ncol(beta)), function(j) {
        v <- sort(beta[, j], decreasing = TRUE)
        idx <- .kneeLocator(v, S = S, polynomial.degree = polynomial.degree)
        if (is.na(idx)) {
          list(cut = NA_real_, why = attr(idx, "reason"))
        } else {
          list(cut = v[[idx]], why = NA_character_)
        }
      })
      cut <- vapply(found, `[[`, numeric(1L), "cut")
      why <- vapply(found, `[[`, character(1L), "why")
    }
    cut <- stats::setNames(as.numeric(cut), nm)

    test <- if (identical(method, "posterior")) ci$lower else beta
    hit <- which(test > rep(cut, each = nrow(beta)) &
                   !is.na(rep(cut, each = nrow(beta))), arr.ind = TRUE)
    out <- data.frame(clone = clone[hit[, "row"]],
                      component = nm[hit[, "col"]],
                      weight = beta[hit],
                      stringsAsFactors = FALSE)
    out <- out[order(match(out$component, nm), -out$weight), , drop = FALSE]
    rownames(out) <- NULL
    mult <- nrow(out) / nrow(beta)

    if (length(why) && any(!is.na(why))) {
      bad <- which(!is.na(why))
      cli::cli_warn(c(
        "{length(bad)} component{?s} ha{?s/ve} no elbow, so no clone is
         assigned to {?it/them}.",
        x = "{.field {nm[bad]}}: {why[bad]}.",
        i = "A weight column with no shape has no non-arbitrary cutoff.
             {.fn kneed} would return one anyway."
      ))
    }
    none <- nrow(beta) - length(unique(out$clone))
    over <- sum(table(out$clone) > 1L)
    if (none > 0L || over > 0L) {
      cli::cli_warn(c(
        "The groups are not a partition of the clones.",
        "*" = "{over} clone{?s} belong{?s/} to more than one component.",
        "*" = "{none} clone{?s} belong{?s/} to none, so {?it drops/they drop}
               out of every comparison.",
        i = if (identical(method, "posterior")) {
          "The cutoff is {.val {signif(cut[[1L]], 3)}} for every component,
           so a clone lands in none because its own interval is too wide
           to clear it, which is what this rule is for. The group sizes do
           not sum to {.val {nrow(beta)}} and the mean membership is
           {.val {signif(mult, 3)}}."
        } else {
          "Each component has its own cutoff, so the group sizes do not
           sum to {.val {nrow(beta)}} and the mean membership is
           {.val {signif(mult, 3)}}. Both directions matter: a clone
           counted twice contributes to two comparisons, and a clone
           counted never biases the groups toward large weights."
        },
        i = "Use {.code method = \"dominant\"} for a partition."
      ))
    }
  }

  out <- .stamp(out, paste0("assign.", method))
  attr(out, "cutoff") <- cut
  attr(out, "multiplicity") <- mult
  attr(out, "n.clone") <- nrow(beta)
  out
}
