## Contract helpers.
##
## Every function here either returns a value the caller declared or aborts
## naming the value that was wrong. None of them repairs anything, and none
## of them guesses a column name.

#' Require a single column name
#'
#' @param x Candidate value.
#' @param arg Argument name, for the message.
#' @return `x`, as a length-one character vector.
#' @keywords internal
.oneName <- function(x, arg) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    cli::cli_abort("{.arg {arg}} must be a single non-empty column name.")
  }
  x
}

#' Require a single non-negative whole number
#'
#' @param x Candidate value.
#' @param arg Argument name, for the message.
#' @return `x`, as a length-one integer.
#' @keywords internal
.oneCount <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x != round(x)) {
    cli::cli_abort("{.arg {arg}} must be a single non-negative whole number.")
  }
  as.integer(x)
}

#' Reduce a column to a comparable atomic vector
#'
#' @param v A column.
#' @param nm Its name, for the message.
#' @return An atomic vector, factors flattened to character.
#' @keywords internal
.asPlain <- function(v, nm) {
  if (is.factor(v)) return(as.character(v))
  if (!is.atomic(v) || is.matrix(v)) {
    cli::cli_abort(c(
      "Column {.field {nm}} is {.cls {class(v)}}, which cannot describe a sample.",
      i = "Supply an atomic column."
    ))
  }
  v
}

#' Locate each sample in the sample metadata
#'
#' @param sample.meta Sample-level metadata, or `NULL`.
#' @param sample.by Column of `sample.meta` holding sample identity, or
#'   `NULL` to use its row names.
#' @param samples Sample names, in the order the columns will take.
#' @return Integer row index per sample, or `NULL` when there is no
#'   metadata.
#' @keywords internal
.metaIndex <- function(sample.meta, sample.by, samples) {
  if (is.null(sample.meta)) return(NULL)
  keys <- if (!is.null(sample.by) && sample.by %in% colnames(sample.meta)) {
    as.character(sample.meta[[sample.by]])
  } else {
    if (.row_names_info(sample.meta) < 0L) {
      cli::cli_abort(c(
        "{.arg sample.meta} has automatic row names and no {.arg sample.by} column.",
        i = "Key it by row name, or name the column holding sample identity."
      ))
    }
    rownames(sample.meta)
  }
  if (anyDuplicated(keys)) {
    dup <- unique(keys[duplicated(keys)])
    cli::cli_abort("{.arg sample.meta} has duplicated sample keys: {.val {utils::head(dup, 5)}}.")
  }
  idx <- match(samples, keys)
  if (anyNA(idx)) {
    cli::cli_abort(c(
      "{sum(is.na(idx))} sample{?s} in {.arg input.data} {?is/are} absent from {.arg sample.meta}.",
      x = "Missing: {.val {utils::head(samples[is.na(idx)], 5)}}.",
      i = if (all(is.na(idx))) "No sample matched at all, so the key is probably the wrong column."
    ))
  }
  idx
}

#' Collapse a row-level column to one value per sample
#'
#' @param v An atomic column, one entry per row of the flat table.
#' @param si Integer sample index per row.
#' @param samples Sample names.
#' @param nm Column name, for the message.
#' @param arg Argument that named it, for the message.
#' @return One value per sample.
#' @keywords internal
.constantBySample <- function(v, si, samples, nm, arg) {
  first <- match(seq_along(samples), si)
  val <- v[first]
  ref <- val[si]
  bad <- which(!(v == ref | (is.na(v) & is.na(ref))))
  if (length(bad)) {
    offend <- unique(samples[si[bad]])
    cli::cli_abort(c(
      "Column {.field {nm}}, named by {.arg {arg}}, is not constant within a sample.",
      x = "{length(offend)} sample{?s} disagree{?s/}, for example {.val {utils::head(offend, 3)}}.",
      i = "A sample is the unit of observation here, so a sample cannot hold two times, two depths or two scopes."
    ))
  }
  val
}

#' Resolve a declared column to one value per sample
#'
#' Looks in `sample.meta` first, then at row level, where the column must
#' be constant within a sample. Present in both and disagreeing is an error
#' rather than a precedence rule applied quietly.
#'
#' @param nm Column name.
#' @param arg Argument that named it, for the message.
#' @param cells The flat count table.
#' @param si Integer sample index per row of `cells`.
#' @param samples Sample names.
#' @param sample.meta Sample-level metadata, or `NULL`.
#' @param meta.idx Row of `sample.meta` per sample, or `NULL`.
#' @return One value per sample.
#' @keywords internal
.sampleColumn <- function(nm, arg, cells, si, samples, sample.meta, meta.idx) {
  in.meta <- !is.null(sample.meta) && nm %in% colnames(sample.meta)
  in.rows <- nm %in% colnames(cells)
  if (!in.meta && !in.rows) {
    cli::cli_abort(c(
      "Column {.field {nm}}, named by {.arg {arg}}, was not found.",
      i = "Searched {.arg sample.meta} and the row-level columns of {.arg input.data}.",
      x = "No alias is tried and no column is inferred."
    ))
  }
  v.meta <- if (in.meta) .asPlain(sample.meta[[nm]], nm)[meta.idx]
  v.rows <- if (in.rows) {
    .constantBySample(.asPlain(cells[[nm]], nm), si, samples, nm, arg)
  }
  if (in.meta && in.rows) {
    bad <- which(!(v.meta == v.rows | (is.na(v.meta) & is.na(v.rows))))
    if (length(bad)) {
      cli::cli_abort(c(
        "Column {.field {nm}} is in both {.arg sample.meta} and {.arg input.data}, and they disagree.",
        x = "{length(bad)} sample{?s} differ{?s/}, for example {.val {utils::head(samples[bad], 3)}}.",
        i = "Remove one copy. Choosing for you would hide whichever is stale."
      ))
    }
  }
  if (in.meta) v.meta else v.rows
}

#' Abort if a separator occurs inside the values it will join
#'
#' @param x A character vector.
#' @param sep The separator.
#' @param field Name of the column, for the message.
#' @return `invisible(TRUE)`.
#' @keywords internal
.checkSepFree <- function(x, sep, field) {
  u <- unique(x)
  hit <- grepl(sep, u, fixed = TRUE)
  if (any(hit)) {
    cli::cli_abort(c(
      "The key separator {.val {sep}} occurs inside {.field {field}}.",
      x = "For example: {.val {utils::head(u[hit], 2)}}.",
      i = "Keys would be ambiguous. Pass a different {.arg sep} to {.fn cloneKey}."
    ))
  }
  invisible(TRUE)
}

#' Paste columns after checking the separator is free
#'
#' @param vals List of vectors.
#' @param sep The separator.
#' @param arg Argument that named the columns, for the message.
#' @return One character vector.
#' @keywords internal
.pasteChecked <- function(vals, sep, arg) {
  nms <- names(vals)
  vals <- lapply(seq_along(vals), function(i) {
    v <- as.character(vals[[i]])
    if (anyNA(v)) {
      cli::cli_abort(c(
        "Scope column {.field {nms[i]}} holds {.val {NA}}.",
        i = "A sample with no scope cannot be placed in a clone's observable block."
      ))
    }
    .checkSepFree(v, sep, nms[i])
    v
  })
  do.call(paste, c(vals, list(sep = sep)))
}

#' Join per-clone annotation into row data
#'
#' @param rd Row data under construction.
#' @param ann The caller's annotation table.
#' @param spec A `cloneKeySpec`.
#' @param clone.scope Named list of per-clone scope values.
#' @return `rd` with the annotation columns appended.
#' @keywords internal
.joinCloneAnnotations <- function(rd, ann, spec, clone.scope) {
  if (!is.data.frame(ann)) {
    ann <- as.data.frame(ann)
  }
  .requireColumns(ann, spec$clone.call, "`clone.annotations`")
  on <- c(spec$clone.call, intersect(names(clone.scope), colnames(ann)))
  add <- setdiff(colnames(ann), on)
  if (!length(add)) {
    cli::cli_abort(c(
      "{.arg clone.annotations} carries nothing beyond its join columns {.field {on}}.",
      i = "Add at least one annotation column."
    ))
  }
  clash <- intersect(add, colnames(rd))
  if (length(clash)) {
    cli::cli_abort("{.arg clone.annotations} column{?s} {.field {clash}} would overwrite row data.")
  }
  side <- c(list(rd[[spec$clone.call]]), clone.scope[setdiff(on, spec$clone.call)])
  akey <- do.call(paste, c(lapply(ann[on], as.character), list(sep = "\r")))
  rkey <- do.call(paste, c(lapply(side, as.character), list(sep = "\r")))
  if (anyDuplicated(akey)) {
    dup <- unique(akey[duplicated(akey)])
    cli::cli_abort(c(
      "{.arg clone.annotations} is not unique on {.field {on}}.",
      x = "{length(dup)} key{?s} occur{?s/} more than once.",
      i = "Aggregate it first. Picking a row for you would be a silent choice."
    ))
  }
  idx <- match(rkey, akey)
  cli::cli_inform("Annotated {sum(!is.na(idx))} of {nrow(rd)} clone{?s} on {.field {on}}.")
  if (all(is.na(idx))) {
    cli::cli_warn(c(
      "No clone matched {.arg clone.annotations}.",
      i = "Check that {.field {spec$clone.call}} holds the same identity in both tables."
    ))
  }
  for (nm in add) rd[[nm]] <- ann[[nm]][idx]
  rd
}

#' Require a suggested package at the point of use
#'
#' @param pkg Package name.
#' @param why One line on what it is needed for.
#' @return `invisible(TRUE)`.
#' @keywords internal
.needs <- function(pkg, why) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cli::cli_abort(c(
      "{.pkg {pkg}} is needed to {why}.",
      i = 'Install it with {.code BiocManager::install("{pkg}")}.'
    ))
  }
  invisible(TRUE)
}
