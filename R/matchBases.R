#' @importFrom stats cor
NULL

#' Match fitted basis components to a reference set
#'
#' A basis decomposition is invariant to relabeling, so "component 3" has no
#' meaning across two fits. Comparing a fit to the truth, or to another fit,
#' therefore needs an assignment first.
#'
#' The assignment maximizes total correlation over all one-to-one pairings,
#' which is the linear sum assignment problem. Taking the best match for
#' each component in turn is not the same thing and can be strictly worse,
#' so the exact solution is used and a test checks it against exhaustive
#' enumeration.
#'
#' @param fitted Matrix of fitted basis values, times by components.
#' @param truth Matrix of reference basis values on the same times.
#' @return A list with `map` giving the reference component matched to each
#'   fitted component, `correlation` per fitted component, the `mean` and
#'   `min` of those, and any `unmatched` reference components.
#' @keywords internal
.matchBases <- function(fitted, truth) {
  if (!is.matrix(fitted) || !is.matrix(truth)) {
    cli::cli_abort("{.arg fitted} and {.arg truth} must both be matrices.")
  }
  if (nrow(fitted) != nrow(truth)) {
    cli::cli_abort(c(
      "{.arg fitted} has {nrow(fitted)} rows and {.arg truth} has {nrow(truth)}.",
      i = "Evaluate both bases on the same times before comparing them."
    ))
  }
  .needs("clue", "match basis components between two fits")
  ## reason: a collapsed component is constant, so its correlation is undefined
  ## rather than small
  cm <- suppressWarnings(stats::cor(fitted, truth))
  cm[!is.finite(cm)] <- 0
  Kf <- ncol(fitted)
  Kt <- ncol(truth)

  ## solve_LSAP needs non-negative entries and at least as many columns as rows.
  if (Kf <= Kt) {
    map <- as.integer(clue::solve_LSAP(cm + 1, maximum = TRUE))
  } else {
    a <- as.integer(clue::solve_LSAP(t(cm) + 1, maximum = TRUE))
    map <- rep(NA_integer_, Kf)
    map[a] <- seq_len(Kt)
  }
  corr <- rep(NA_real_, Kf)
  got <- !is.na(map)
  corr[got] <- cm[cbind(which(got), map[got])]
  list(
    map = map,
    correlation = corr,
    ## reason: with more fitted components than true ones the surplus components
    ## have no match and their correlation is NA
    mean = mean(corr, na.rm = TRUE),
    min = suppressWarnings(min(corr, na.rm = TRUE)),
    unmatched = setdiff(seq_len(Kt), map[got])
  )
}

#' Total correlation of an assignment
#'
#' @param cm Correlation matrix, fitted by reference.
#' @param perm Reference component per fitted component.
#' @return The summed correlation.
#' @keywords internal
.assignmentScore <- function(cm, perm) {
  sum(cm[cbind(seq_along(perm), perm)])
}
