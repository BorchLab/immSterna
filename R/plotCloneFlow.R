#' Draw clone frequencies flowing through time
#'
#' One ribbon per clone, its height the clone's fitted frequency at each
#' timepoint, colored by the component it leans on most. A clone that
#' contracts and returns has a ribbon that narrows and widens again.
#'
#' @param x A [SternaFit-class].
#' @param times Times to draw at, or `NULL` for the observed sample times.
#' @param clones Clone names to draw, or `NULL` for the largest.
#' @param top How many to draw when `clones` is `NULL`. An alluvial plot
#'   of a whole repertoire is a solid block.
#' @param export.table Return the data instead of the plot.
#' @return A `ggplot` object, or a `data.frame` carrying `method_version`.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' head(plotCloneFlow(fit, top = 5, export.table = TRUE))
#' @export
plotCloneFlow <- function(x,
                          times = NULL,
                          clones = NULL,
                          top = 50L,
                          export.table = FALSE) {
  .checkPlotArgs(x, export.table)
  if (is.null(times)) {
    times <- if (is(x@data, "TrajectorySet")) {
      sort(unique(as.numeric(
        SummarizedExperiment::colData(x@data)[[x@data@timeVar]])))
    } else {
      .fitGrid(x, 8L)
    }
  }
  if (length(times) < 2L) {
    cli::cli_abort(c(
      "{.arg times} has {.val {length(times)}} value{?s}.",
      i = "A flow needs at least two timepoints to flow between."
    ))
  }
  keep <- .pickClones(x, clones, top, "flow figure")

  d <- .fittedLong(x, times)
  d <- d[d$clone %in% keep, , drop = FALSE]
  dom <- .dominantComponent(x)
  names(dom) <- rownames(x@beta)
  d$component <- dom[d$clone]
  d$time <- factor(d$time, levels = sort(unique(d$time)))
  if (export.table) return(.stamp(d, .fitVersion(x)))

  .needs("ggalluvial", "draw a clone flow figure")
  ggplot(d, aes(x = .data$time, y = .data$value, alluvium = .data$clone,
                fill = .data$component)) +
    ggalluvial::geom_alluvium(alpha = 0.75, decreasing = FALSE) +
    labs(x = "Time", y = "Fitted frequency", fill = "Component") +
    .sternaTheme()
}
