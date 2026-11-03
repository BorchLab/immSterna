#' Draw fitted trajectories against the counts they were fitted to
#'
#' The fitted mean as a line and the observed frequency as points, so that a
#' fit that does not follow its data is visible rather than inferred.
#' Observed frequency is the count divided by that sample's depth, which is
#' the quantity the likelihood actually models.
#'
#' @param x A [SternaFit-class].
#' @param clones Clone names to draw, or `NULL` for the largest.
#' @param top How many to draw when `clones` is `NULL`.
#' @param n Grid size for the fitted line.
#' @param show.observed Draw the observed frequencies as points.
#' @param export.table Return the data instead of the plot.
#' @return A `ggplot` object, or a `data.frame` carrying `method_version`.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' head(plotTrajectory(fit, top = 3, export.table = TRUE))
#' @export
plotTrajectory <- function(x,
                           clones = NULL,
                           top = 12L,
                           n = 200L,
                           show.observed = TRUE,
                           export.table = FALSE) {
  .checkPlotArgs(x, export.table)
  keep <- .pickClones(x, clones, top, "trajectory panel")
  grid <- .fitGrid(x, .oneCount(n, "n"))
  fitted <- .fittedLong(x, grid)
  fitted <- fitted[fitted$clone %in% keep, , drop = FALSE]
  fitted$kind <- "fitted"

  obs <- NULL
  if (show.observed) {
    if (!is(x@data, "TrajectorySet")) {
      cli::cli_abort(c(
        "{.arg x} carries no data, so there is nothing observed to draw.",
        i = "Set {.code show.observed = FALSE}."
      ))
    }
    fl <- .flattenTrajectories(x@data)
    obs <- data.frame(
      clone = rownames(x@data)[fl$clone],
      time = fl$time,
      value = fl$count / fl$depth,
      kind = "observed",
      stringsAsFactors = FALSE
    )
    obs <- obs[obs$clone %in% keep, , drop = FALSE]
  }

  d <- rbind(fitted, obs)
  d$clone <- factor(d$clone, levels = keep)
  if (export.table) return(.stamp(d, .fitVersion(x)))

  p <- ggplot(mapping = aes(x = .data$time, y = .data$value)) +
    geom_line(data = d[d$kind == "fitted", , drop = FALSE],
              aes(group = .data$clone), linewidth = 0.8)
  if (!is.null(obs) && nrow(obs)) {
    p <- p + geom_point(data = d[d$kind == "observed", , drop = FALSE],
                        size = 1.4, alpha = 0.8)
  }
  p + facet_wrap(~ .data$clone, scales = "free_y") +
    labs(x = "Time", y = "Frequency") +
    .sternaTheme()
}
