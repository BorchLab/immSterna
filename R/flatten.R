#' @importFrom methods setMethod callNextMethod show
NULL

#' The sampling design of a trajectory set
#'
#' Returns the column names a [TrajectorySet-class] was built with, so that
#' downstream code reads the design rather than re-deriving it, and so a
#' user can see what was declared.
#'
#' @param x A [TrajectorySet-class].
#' @return A named list.
#' @examples
#' bulk <- data.frame(
#'   sample = rep(c("a0", "a30"), each = 2), subject = "A",
#'   day = rep(c(0, 30), each = 2), aa = c("CASSL", "CASSF"),
#'   count = c(5, 2, 9, 1)
#' )
#' tr <- combineTrajectories(bulk,
#'   clone.key = cloneKey("exact", clone.call = "aa", scope.by = "subject"),
#'   time.by = "day", sample.by = "sample", depth.by = "total",
#'   count.by = "count", group.by = "subject")
#' trajectoryDesign(tr)
#' @export
trajectoryDesign <- function(x) {
  if (!is(x, "TrajectorySet")) {
    cli::cli_abort("{.arg x} must be a {.cls TrajectorySet}, not {.cls {class(x)}}.")
  }
  list(
    time = x@timeVar,
    depth = x@depthVar,
    floor = x@floorVar,
    groups = x@groupVars,
    block = x@blockVar,
    cloneKey = x@cloneKeySpec,
    methodVersion = x@methodVersion
  )
}

#' Expand a trajectory set to flat observation vectors
#'
#' Every clone-sample pair inside a clone's observable block is enumerated, with
#' its count, which is zero when the clone was looked for and not found. Pairs
#' outside the block are never enumerated, so they contribute nothing, and no
#' sentinel value is needed to say so.
#'
#' The result is deliberately four parallel flat vectors rather than a matrix
#' or a list of per-clone pieces. RTMB tapes an objective once, and a tape
#' built from a loop over clones is enormous, so the likelihood has to be
#' written as vectorized arithmetic over indices.
#'
#' @param x A [TrajectorySet-class].
#' @return A list with integer `clone` and `sample` indices into the rows
#'   and columns of `x`, numeric `count` and `depth`, numeric `time`, the
#'   per-observation `floor` or `NULL`, and the dimensions.
#' @keywords internal
.flattenTrajectories <- function(x) {
  cnt <- SummarizedExperiment::assay(x, "count")
  bv <- x@blockVar
  rb <- as.character(SummarizedExperiment::rowData(x)[[bv]])
  cb <- as.character(SummarizedExperiment::colData(x)[[bv]])
  blocks <- unique(rb)

  missing.block <- setdiff(blocks, cb)
  if (length(missing.block)) {
    cli::cli_abort(c(
      "{length(missing.block)} observable block{?s} h{?as/ave} clones but no samples.",
      x = "For example: {.val {utils::head(missing.block, 3)}}.",
      i = "A clone that could not have been observed anywhere cannot be fitted."
    ))
  }

  pieces <- lapply(blocks, function(b) {
    ri <- which(rb == b)
    ci <- which(cb == b)
    ## reason: a block is one scope, so this dense slice is clones in one
    ## subject by that subject's samples, which is small even when the full
    ## matrix would not be.
    y <- as.vector(as.matrix(cnt[ri, ci, drop = FALSE]))
    list(clone = rep(ri, times = length(ci)),
         sample = rep(ci, each = length(ri)),
         count = y)
  })

  oc <- unlist(lapply(pieces, `[[`, "clone"), use.names = FALSE)
  os <- unlist(lapply(pieces, `[[`, "sample"), use.names = FALSE)
  y <- unlist(lapply(pieces, `[[`, "count"), use.names = FALSE)
  cd <- SummarizedExperiment::colData(x)

  list(
    clone = as.integer(oc),
    sample = as.integer(os),
    count = as.numeric(y),
    depth = as.numeric(cd[[x@depthVar]])[os],
    time = as.numeric(cd[[x@timeVar]])[os],
    floor = if (is.na(x@floorVar)) NULL else as.numeric(cd[[x@floorVar]])[os],
    nClone = nrow(x),
    nSample = ncol(x)
  )
}

#' @param object A [TrajectorySet-class].
#' @rdname TrajectorySet-class
setMethod("show", "TrajectorySet", function(object) {
  methods::callNextMethod()
  d <- trajectoryDesign(object)
  scope <- if (is.null(d$cloneKey$scope.by)) "global" else {
    paste(d$cloneKey$scope.by, collapse = " + ")
  }
  cli::cli_inform(c(
    "---",
    "*" = "time: {.field {d$time}}; depth: {.field {d$depth}}",
    "*" = "clone key: {.field {d$cloneKey$clone.call}} ({d$cloneKey$mode}), scope {.field {scope}}",
    "*" = "groups: {.field {if (length(d$groups)) d$groups else 'none'}}",
    "*" = "method: {.val {d$methodVersion}}"
  ))
})
