## Method versions, one per statistic family.
##
.METHOD_VERSIONS <- c(
  trajectory.set    = "trajectorySet/1",
  fit.sterna        = "sterna.fit/1",
  fit.sterna.bb     = "sterna.bb.fit/1",
  fit.decomptcr     = "decomptcr.fit/1",
  lineage.scoper    = "lineage.scoper/1",
  lineage.immapex   = "lineage.immapex/1",
  merge.decomptcr   = "merge.decomptcr/1",
  merge.correlation = "merge.correlation/1",
  assign.knee       = "assign.knee/1",
  assign.quantile   = "assign.quantile/1",
  assign.dominant   = "assign.dominant/1",
  assign.posterior  = "assign.posterior/1",
  interval.laplace  = "interval.laplace/1",
  group.mean        = "group.mean/1",
  group.amplitude   = "group.amplitude/1",
  group.median      = "group.median/1",
  test.summary      = "test.summary/1",
  test.permutation  = "test.permutation/1",
  test.mixed        = "test.mixed/1",
  test.clone        = "test.clone/1",
  select.k          = "select.k/1",
  stability         = "stability/1",
  recovery          = "recovery/1",
  recovery.holdout  = "recovery.holdout/1",
  conditioning      = "conditioning/1",
  weight.collapse   = "weight.collapse/1"
)

#' Look up the method version for a statistic family
#'
#' @param key Name of a statistic family, such as `"test.permutation"`.
#' @return A single character string, the method version.
#' @keywords internal
.methodVersion <- function(key) {
  if (length(key) != 1L || !key %in% names(.METHOD_VERSIONS)) {
    cli::cli_abort(c(
      "{.val {key}} is not a known statistic family.",
      i = "Known families: {.val {names(.METHOD_VERSIONS)}}."
    ))
  }
  .METHOD_VERSIONS[[key]]
}

#' Stamp a method version onto an output table
#'
#' Every table leaving this package carries the version of the statistic that
#' produced it. A guard test asserts this for every export.
#'
#' @param x A `data.frame`.
#' @param key Name of a statistic family.
#' @return `x` with a `method_version` column appended.
#' @keywords internal
.stamp <- function(x, key) {
  if (!is.data.frame(x)) {
    cli::cli_abort("{.arg x} must be a data.frame, not {.cls {class(x)}}.")
  }
  ## `length.out`, not a bare assignment: a statistic can legitimately
  ## select nothing, and `x$col <- <scalar>` on a zero-row data frame is a
  ## base R error ("replacement has 1 row, data has 0") rather than an
  ## empty column. An empty result still has to carry its stamp.
  x$method_version <- rep(.methodVersion(key), length.out = nrow(x))
  x
}

#' Record the provenance of a computation
#'
#' @param call The matched call.
#' @param config Fully resolved configuration, every default made explicit.
#' @param seed The seed used.
#' @param extra Named list of anything else worth recording.
#' @return A named list.
#' @keywords internal
.provenance <- function(call, config, seed, extra = list()) {
  pkgs <- c("immSterna", "RTMB", "TMB", "Matrix", "splines")
  versions <- vapply(pkgs, function(p) {
    ## reason: a package that is not installed has no version, and
    ## recording NA for it is the right answer rather than failing a fit
    ## over a provenance field.
    tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  }, character(1L))
  c(list(
    call        = call,
    config      = config,
    seed        = seed,
    r_version   = R.version.string,
    packages    = versions,
    timestamp   = Sys.time()
  ), extra)
}
