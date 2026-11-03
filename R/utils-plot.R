#' @importFrom ggplot2 ggplot aes geom_line geom_point geom_raster facet_wrap
#' @importFrom ggplot2 labs scale_fill_viridis_c theme_bw theme element_blank
#' @importFrom ggplot2 element_text .data
NULL

## Plot helpers.
##
## Every plotting function here takes `export.table`, and returns the data
## it would have drawn when that is TRUE. Two reasons: a reader can check
## the number behind a panel without re-deriving it, and the test suite can
## assert on the data without rendering anything.
##
## No combined plots. Faceting is ggplot's own answer to showing a grouping
## and it keeps one object returned rather than a composition that cannot
## be further modified.

#' Which statistic produced a fit
#'
#' @param x A [SternaFit-class].
#' @return A key for [.methodVersion()].
#' @keywords internal
.fitVersion <- function(x) {
  if (identical(x@engine, "decomptcr")) return("fit.decomptcr")
  if (identical(x@config$likelihood, "beta-binomial")) {
    return("fit.sterna.bb")
  }
  "fit.sterna"
}

#' The fitted expected frequency, under whichever link the fit used
#'
#' \eqn{s_i \sum_k \beta_{ik} b_k(t)} is the fitted frequency under the
#' negative binomial's log link and the **odds** of it under the
#' beta-binomial's logit link, because there `scale` and the weights
#' parameterize the logit. Anything presenting a frequency has to know
#' which, so it asks here rather than multiplying the slots itself.
#'
#' @param x A [SternaFit-class].
#' @param b A times by `K` matrix of basis values, from [basisCurves()].
#' @return A clones by times matrix of expected frequencies.
#' @keywords internal
.fittedMean <- function(x, b) {
  m <- (x@scale * x@beta) %*% t(b)
  if (identical(x@config$likelihood, "beta-binomial")) m / (1 + m) else m
}

#' The house theme
#'
#' @return A `ggplot2` theme.
#' @keywords internal
.sternaTheme <- function() {
  theme_bw() +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"))
}

#' Check a fit and a table-or-plot switch
#'
#' @param x Candidate fit.
#' @param export.table Candidate flag.
#' @return `invisible(TRUE)`, or an error.
#' @keywords internal
.checkPlotArgs <- function(x, export.table) {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  if (length(export.table) != 1L || !is.logical(export.table) ||
      is.na(export.table)) {
    cli::cli_abort("{.arg export.table} must be {.val TRUE} or {.val FALSE}.")
  }
  invisible(TRUE)
}

#' Fitted mean frequency of every clone at given times
#'
#' @param x A [SternaFit-class].
#' @param times Times to evaluate at.
#' @return A long `data.frame` with `clone`, `time` and `value`.
#' @keywords internal
.fittedLong <- function(x, times) {
  b <- basisCurves(x, times = times)
  mu <- .fittedMean(x, b)
  data.frame(
    clone = rep(rownames(x@beta), times = length(times)),
    time = rep(times, each = nrow(x@beta)),
    value = as.vector(mu),
    stringsAsFactors = FALSE
  )
}

#' Each clone's largest component
#'
#' @param x A [SternaFit-class].
#' @return A character vector, one component name per clone.
#' @keywords internal
.dominantComponent <- function(x) {
  nm <- colnames(x@beta)
  if (is.null(nm)) nm <- paste0("b", seq_len(ncol(x@beta)))
  ## Ties go to the first, which is ordered basis
  nm[apply(x@beta, 1L, which.max)]
}

#' Pick the clones to draw, and say which were left out
#'
#' @param x A [SternaFit-class].
#' @param clones Requested clone names, or `NULL`.
#' @param top How many to keep when `clones` is `NULL`.
#' @param what What the caller is drawing, for the message.
#' @return A character vector of clone names.
#' @keywords internal
.pickClones <- function(x, clones, top, what) {
  all.clones <- rownames(x@beta)
  if (!is.null(clones)) {
    miss <- setdiff(clones, all.clones)
    if (length(miss)) {
      cli::cli_abort(c(
        "{length(miss)} requested clone{?s} {?is/are} not in the fit.",
        x = "For example {.val {utils::head(miss, 3)}}."
      ))
    }
    return(clones)
  }
  top <- .oneCount(top, "top")
  if (top >= length(all.clones)) return(all.clones)
  keep <- all.clones[order(x@scale, decreasing = TRUE)][seq_len(top)]
  ## No silent caps: a panel that shows 50 of 900 clones has to say so
  cli::cli_inform(c(
    "i" = "Drawing the {top} largest clone{?s} of {length(all.clones)} in the
           {what}; {length(all.clones) - top} {?is/are} not shown.",
    " " = "Pass {.arg clones} to choose them yourself."
  ))
  keep
}
