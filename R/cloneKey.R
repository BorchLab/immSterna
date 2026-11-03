#' @importFrom cli cli_abort cli_warn cli_inform
NULL

#' Declare how a clone's identity is built
#'
#' `cloneKey()` is a specification. It records which column carries a clone's
#' identity, whether that identity is an exact sequence or a lineage called
#' upstream, and which columns bound the scope inside which one identity means
#' one trajectory.
#'
#' @section Why scope is one argument and not two:
#' The same CDR3 recovered from two subjects is two trajectories, not one.
#' Prefixing the identity with `scope.by` says so. It is also the same
#' statement as "a clone from subject A could only ever have been observed
#' in subject A's samples", which is what [TrajectorySet-class] calls the
#' observable block. One argument, because two could disagree.
#'
#' With `scope.by = NULL` the identity is global. One pooled repertoire, and
#' every absent clone-sample cell is a measured zero.
#'
#' @section `"exact"` against `"column"`:
#' Under `mode = "exact"` two rows carrying the same string are the same
#' clone, and rows with a missing identity are dropped with the count
#' reported. That is the right treatment of a cell with no recovered
#' receptor.
#'
#' Under `mode = "column"` the identity is a lineage id produced upstream.
#' A missing id is then an error rather than a dropped row, because the
#' usual way to produce one is a graph-based clustering that returns `NA`
#' for every unconnected sequence.
#'
#' @param mode `"exact"` for sequence identity, `"column"` for a lineage id
#'   called upstream.
#' @param clone.call Name of the column holding the identity. For
#'   scRepertoire input one of `CTaa`, `CTnt`, `CTstrict` or `CTgene`; for
#'   bulk input whatever the caller's table uses.
#' @param scope.by Character vector of columns bounding the scope, or `NULL`
#'   for a single global scope.
#' @param sep Separator between the scope prefix and the identity. Must not
#'   occur inside either, and that is checked when the key is built.
#'
#' @return An object of class `cloneKeySpec`.
#'
#' @examples
#' cloneKey("exact", clone.call = "CTstrict", scope.by = "subject")
#' cloneKey("column", clone.call = "lineage_id", scope.by = c("subject", "chain"))
#' @export
cloneKey <- function(mode = c("exact", "column"),
                     clone.call,
                     scope.by = NULL,
                     sep = "|") {
  mode <- match.arg(mode)
  if (missing(clone.call) || !is.character(clone.call) ||
      length(clone.call) != 1L || is.na(clone.call) || !nzchar(clone.call)) {
    cli::cli_abort("{.arg clone.call} must be a single non-empty column name.")
  }
  if (!is.null(scope.by)) {
    if (!is.character(scope.by) || !length(scope.by) || anyNA(scope.by) ||
        !all(nzchar(scope.by))) {
      cli::cli_abort("{.arg scope.by} must be a character vector of column names, or NULL.")
    }
    if (anyDuplicated(scope.by)) {
      cli::cli_abort("{.arg scope.by} holds duplicates: {.val {scope.by[duplicated(scope.by)]}}.")
    }
    if (clone.call %in% scope.by) {
      cli::cli_abort("{.arg clone.call} {.val {clone.call}} also appears in {.arg scope.by}.")
    }
  }
  if (!is.character(sep) || length(sep) != 1L || is.na(sep) || !nzchar(sep)) {
    cli::cli_abort("{.arg sep} must be a single non-empty string.")
  }
  structure(
    list(mode = mode, clone.call = clone.call, scope.by = scope.by, sep = sep),
    class = "cloneKeySpec"
  )
}

#' @param x A `cloneKeySpec`.
#' @param ... Ignored.
#' @rdname cloneKey
#' @export
print.cloneKeySpec <- function(x, ...) {
  scope <- if (is.null(x$scope.by)) "global" else paste(x$scope.by, collapse = " + ")
  cli::cli_inform(c(
    "A clone key specification",
    "*" = "identity: {.field {x$clone.call}} ({x$mode})",
    "*" = "scope: {.field {scope}}"
  ))
  invisible(x)
}

#' Check that a clone key specification is one of ours
#'
#' @param spec Candidate specification.
#' @return The specification, unchanged.
#' @keywords internal
.checkCloneKey <- function(spec) {
  if (!inherits(spec, "cloneKeySpec")) {
    cli::cli_abort(c(
      "{.arg clone.key} must come from {.fn cloneKey}.",
      x = "Got {.cls {class(spec)}}.",
      i = 'For example {.code cloneKey("exact", clone.call = "CTstrict", scope.by = "subject")}.'
    ))
  }
  spec
}
