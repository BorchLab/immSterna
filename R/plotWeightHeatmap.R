#' Draw the clone by component weight matrix
#'
#' The figure the published analysis builds its clustering on. Rows are clones,
#' columns are components, color is the weight. Rows are ordered by
#' hierarchical clustering of the weights by default, which is what makes
#' blocks visible.
#'
#' @param x A [SternaFit-class].
#' @param group.by Name of a `rowData` column to facet by, or `NULL`.
#' @param clones Clone names to draw, or `NULL` for the largest.
#' @param top How many to draw when `clones` is `NULL`.
#' @param cluster.rows Order clones by hierarchical clustering of their
#'   weights. `FALSE` keeps the order they are stored in.
#' @param export.table Return the data instead of the plot.
#' @return A `ggplot` object, or a `data.frame` carrying `method_version`.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' head(plotWeightHeatmap(fit, export.table = TRUE))
#' @export
plotWeightHeatmap <- function(x,
                              group.by = NULL,
                              clones = NULL,
                              top = 200L,
                              cluster.rows = TRUE,
                              export.table = FALSE) {
  .checkPlotArgs(x, export.table)
  keep <- .pickClones(x, clones, top, "heatmap")
  beta <- x@beta[keep, , drop = FALSE]

  ord <- rownames(beta)
  if (isTRUE(cluster.rows) && nrow(beta) > 2L) {
    ## Euclidean on the weights with average linkage
    h <- stats::hclust(stats::dist(beta, method = "euclidean"),
                       method = "average")
    ord <- rownames(beta)[h$order]
  }

  d <- data.frame(
    clone = rep(rownames(beta), times = ncol(beta)),
    component = rep(colnames(beta), each = nrow(beta)),
    weight = as.vector(beta),
    stringsAsFactors = FALSE
  )
  if (!is.null(group.by)) {
    group.by <- .oneName(group.by, "group.by")
    rd <- SummarizedExperiment::rowData(x@data)
    if (!group.by %in% colnames(rd)) {
      cli::cli_abort(c(
        "Column {.field {group.by}} is not in {.fn rowData}.",
        i = "Available: {.val {colnames(rd)}}."
      ))
    }
    g <- as.character(.asPlain(rd[[group.by]], group.by))
    d$group <- g[match(d$clone, rownames(rd))]
  }
  d$clone <- factor(d$clone, levels = ord)
  if (export.table) return(.stamp(d, .fitVersion(x)))

  p <- ggplot(d, aes(x = .data$component, y = .data$clone,
                     fill = .data$weight)) +
    geom_raster() +
    scale_fill_viridis_c(limits = c(0, max(d$weight))) +
    labs(x = "Component", y = sprintf("Clone (n = %d)", length(keep)),
         fill = "Weight") +
    .sternaTheme() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  if (!is.null(group.by)) p <- p + facet_wrap(~ .data$group, scales = "free_y")
  p
}
