#' Draw the shared basis
#'
#' The library of temporal shapes every clone is built from. With the `sterna`
#' engine the components are canonically ordered by peak time and each peaks at
#' one, so the panel can be read left to right; with the faithful engine they
#' are in whatever order the fit produced, because reordering them would be an
#' improvement and an improvement is a deviation.
#'
#' @param x A [SternaFit-class].
#' @param times Times to evaluate at, or `NULL` for an even grid.
#' @param n Length of that grid.
#' @param export.table Return the data instead of the plot.
#' @return A `ggplot` object, or a `data.frame` carrying `method_version`.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' head(plotBasis(fit, export.table = TRUE))
#' @export
plotBasis <- function(x,
                      times = NULL,
                      n = 200L,
                      export.table = FALSE) {
  .checkPlotArgs(x, export.table)
  d <- basisCurves(x, times = times, n = n, export.table = TRUE)
  if (export.table) return(d)
  ggplot(d, aes(x = .data$time, y = .data$value, color = .data$component)) +
    geom_line(linewidth = 1) +
    labs(x = "Time", y = "Component value", color = "Component") +
    .sternaTheme()
}
