#' @importFrom methods setClass setValidity new slot slot<- is validObject
#' @importFrom SummarizedExperiment SummarizedExperiment assay assayNames
#' @importFrom SummarizedExperiment colData rowData
NULL

#' A set of clonal trajectories
#'
#' Extends [SummarizedExperiment::SummarizedExperiment] with the sampling
#' design needed to model a trajectory: which `colData` column holds
#' continuous time, which holds sequencing depth, which holds the detection
#' floor, which columns define grouping, and which defines a clone's
#' observable scope.
#'
#' Rows are clones or lineages, columns are samples, and `assay(x, "count")`
#' holds observed counts.
#'
#' @section The three observation states:
#' A trajectory has three distinct states per clone-sample cell, and
#' conflating the last two is the single most common error in this kind of
#' analysis.
#'
#' \describe{
#'   \item{observed positive}{`count > 0`, carrying `depth`.}
#'   \item{observed zero}{The sample exists and lies in the clone's
#'     observable block. The clone was looked for and not found. This is
#'     informative, and *how* informative is a function of depth.}
#'   \item{not sampled}{The sample lies outside the clone's observable
#'     block. Contributes nothing.}
#' }
#'
#' The second and third are not stored per element. They are derived in
#' `O(n + m)` from `blockVar`: a clone could only ever have been observed in
#' samples sharing its block. That is why no sentinel value is needed, and
#' why a positive count outside a clone's block is a validity error rather
#' than data, since it means the clone key collided across blocks.
#'
#' @slot timeVar Name of the `colData` column holding continuous time.
#' @slot depthVar Name of the `colData` column holding sequencing depth.
#' @slot floorVar Name of the `colData` column holding the detection floor,
#'   or `NA_character_` when every zero is a true zero.
#' @slot groupVars Names of `colData` columns defining grouping, outermost
#'   first.
#' @slot blockVar Name of the column, present in both `rowData` and
#'   `colData`, defining observable scope.
#' @slot cloneKeySpec The `cloneKey()` specification used to build row names.
#' @slot methodVersion Version of the statistic that produced this object.
#'
#' @name TrajectorySet-class
#' @exportClass TrajectorySet
setClass("TrajectorySet",
  contains = "SummarizedExperiment",
  slots = c(
    timeVar       = "character",
    depthVar      = "character",
    floorVar      = "character",
    groupVars     = "character",
    blockVar      = "character",
    cloneKeySpec  = "list",
    methodVersion = "character"
  ),
  prototype = list(
    timeVar       = NA_character_,
    depthVar      = NA_character_,
    floorVar      = NA_character_,
    groupVars     = character(0L),
    blockVar      = NA_character_,
    cloneKeySpec  = list(),
    methodVersion = NA_character_
  )
)

setValidity("TrajectorySet", function(object) {
  msg <- character(0L)
  cd <- SummarizedExperiment::colData(object)
  rd <- SummarizedExperiment::rowData(object)

  if (!"count" %in% SummarizedExperiment::assayNames(object)) {
    msg <- c(msg, "assay 'count' is required")
    return(msg)
  }
  cnt <- SummarizedExperiment::assay(object, "count")

  ## G3: the -1 sentinel never comes back. A measured zero is a zero and a
  ## not-sampled cell is absent from the clone's block, so there is nothing
  ## for a negative value to mean.
  ## reason: NA has its own check two lines down, and leaving it in here
  ## would make `min()` return NA, `NA < 0` return NA, and the `if` signal
  ## an error instead of this validity method reporting one.
  if (length(cnt) && min(cnt, na.rm = TRUE) < 0) {
    msg <- c(msg, "assay 'count' holds negative values; a sentinel encoding is not permitted")
  }
  if (anyNA(cnt)) {
    msg <- c(msg, "assay 'count' holds NA; use the observable block to encode 'not sampled'")
  }

  for (nm in c("timeVar", "depthVar")) {
    v <- slot(object, nm)
    if (is.na(v) || !v %in% colnames(cd)) {
      msg <- c(msg, sprintf("%s '%s' is not a colData column", nm, v))
    }
  }
  if (!is.na(object@timeVar) && object@timeVar %in% colnames(cd)) {
    tv <- cd[[object@timeVar]]
    if (!is.numeric(tv) || anyNA(tv) || any(!is.finite(tv))) {
      msg <- c(msg, sprintf("time column '%s' must be finite and numeric", object@timeVar))
    }
  }
  if (!is.na(object@depthVar) && object@depthVar %in% colnames(cd)) {
    dv <- cd[[object@depthVar]]
    ## An NA depth used to pass, because `any(NA <= 0, na.rm = TRUE)` is
    ## FALSE. A missing depth is not a positive depth, so it is named.
    if (!is.numeric(dv) || anyNA(dv) || any(dv <= 0)) {
      msg <- c(msg, sprintf("depth column '%s' must be positive and non-missing",
                            object@depthVar))
    }
  }
  if (!is.na(object@floorVar) && !object@floorVar %in% colnames(cd)) {
    msg <- c(msg, sprintf("floor column '%s' is not a colData column", object@floorVar))
  }
  bad <- setdiff(object@groupVars, colnames(cd))
  if (length(bad)) {
    msg <- c(msg, sprintf("groupVars not in colData: %s", paste(bad, collapse = ", ")))
  }
  if (!is.na(object@blockVar)) {
    if (!object@blockVar %in% colnames(cd)) {
      msg <- c(msg, sprintf("blockVar '%s' is not a colData column", object@blockVar))
    }
    if (!object@blockVar %in% colnames(rd)) {
      msg <- c(msg, sprintf("blockVar '%s' is not a rowData column", object@blockVar))
    }
  }
  if (length(msg)) msg else TRUE
})

#' A fitted basis decomposition
#'
#' @slot engine Either `"sterna"` or `"decomptcr"`.
#' @slot methodVersion Version of the fitting statistic.
#' @slot config Fully resolved configuration, every default made explicit.
#' @slot basisSpec Basis family, knots and time map. Stored as a
#'   specification, never as a closure: a closure captures its environment,
#'   serializes unpredictably, and would make `saveRDS` a reproducibility
#'   hazard. `basisFunctions()` rebuilds the design from this.
#' @slot basisPar Basis coefficients.
#' @slot beta Clone by component weight matrix, rows on the simplex.
#' @slot scale Per-clone amplitude.
#' @slot dispersion Likelihood dispersion.
#' @slot K Number of components.
#' @slot timeMap Affine map between observed time and the internal axis,
#'   stored in both directions.
#' @slot convergence Objective trace, iterations, gradient norm, status.
#'   Recorded even for the faithful engine, which has no convergence check:
#'   the behavior is reproduced, the concealment is not.
#' @slot seed The seed used.
#' @slot sdreport A `TMB` `sdreport` object, or `NULL`.
#' @slot data The `TrajectorySet` that was fitted, carried so that a plot
#'   cannot be drawn against the wrong data.
#' @slot provenance Named list from `.provenance()`.
#'
#' @name SternaFit-class
#' @exportClass SternaFit
setClass("SternaFit",
  slots = c(
    engine        = "character",
    methodVersion = "character",
    config        = "list",
    basisSpec     = "list",
    basisPar      = "matrix",
    beta          = "matrix",
    scale         = "numeric",
    dispersion    = "numeric",
    K             = "integer",
    timeMap       = "list",
    convergence   = "list",
    seed          = "integer",
    sdreport      = "ANY",
    data          = "ANY",
    provenance    = "list"
  )
)

setValidity("SternaFit", function(object) {
  msg <- character(0L)
  if (!object@engine %in% c("sterna", "decomptcr")) {
    msg <- c(msg, sprintf("engine must be 'sterna' or 'decomptcr', not '%s'", object@engine))
  }
  if (is.na(object@methodVersion)) {
    msg <- c(msg, "methodVersion is missing")
  }
  if (ncol(object@beta) != object@K) {
    msg <- c(msg, sprintf("beta has %d columns but K is %d", ncol(object@beta), object@K))
  }
  if (nrow(object@beta) != length(object@scale)) {
    msg <- c(msg, sprintf("beta has %d rows but scale has length %d",
                          nrow(object@beta), length(object@scale)))
  }
  if (nrow(object@beta) > 0L) {
    rs <- rowSums(object@beta)
    if (max(abs(rs - 1)) > 1e-8) {
      msg <- c(msg, sprintf("beta rows must sum to 1; worst deviation %.3e", max(abs(rs - 1))))
    }
    if (min(object@beta) < -1e-12) {
      msg <- c(msg, "beta holds negative weights")
    }
  }
  if (length(msg)) msg else TRUE
})
