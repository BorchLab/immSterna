#' @importFrom methods slot
NULL

## Input adapters.
##
## Four accepted shapes converge on one flat table with columns .sample,
## .id and .count, plus whichever declared metadata columns were found at
## row level. Dispatch is inherits() branching in one small helper rather
## than S4 methods, because the branches share almost all of their work and
## a user reading this file should be able to see every accepted shape at
## once.

#' Reserved depth specifications
#'
#' `"cells"` is the number of rows carrying a usable identity in a sample,
#' which is the right denominator for a single-cell frequency. `"total"` is
#' the sum of the supplied counts in a sample, which is correct only if the
#' table is unfiltered.
#'
#' @return A character vector of the reserved words `depth.by` accepts in
#'   place of a column name.
#' @keywords internal
.DEPTH_LITERALS <- c("cells", "total")

#' Convert any accepted input to one flat count table
#'
#' @param input.data scRepertoire-style list, Seurat, SingleCellExperiment
#'   or a bulk long `data.frame`.
#' @param spec A `cloneKeySpec`.
#' @param sample.by Name of the column holding sample identity, or `NULL`
#'   to use the names of a list.
#' @param count.by Name of the count column for bulk input, `NULL` for
#'   single-cell input where a row is one cell.
#' @param want Declared column names that may be resolved at row level.
#' @return A list with `cells`, `depth.mode` and `source`.
#' @keywords internal
.asCellTable <- function(input.data, spec, sample.by, count.by, want) {
  if (is(input.data, "TrajectorySet")) {
    cli::cli_abort(c(
      "{.arg input.data} is already a {.cls TrajectorySet}.",
      i = "{.fn combineTrajectories} builds one; it does not take one."
    ))
  }
  if (is.data.frame(input.data)) {
    return(.cellsFromBulk(input.data, spec, sample.by, count.by, want))
  }
  if (inherits(input.data, "Seurat")) {
    ## reason: slot() reads meta.data without needing SeuratObject's `[[`
    return(.cellsFromSingleCell(methods::slot(input.data, "meta.data"),
                                spec, sample.by, count.by, want, "Seurat"))
  }
  if (inherits(input.data, "SummarizedExperiment")) {
    return(.cellsFromSingleCell(as.data.frame(SummarizedExperiment::colData(input.data)),
                                spec, sample.by, count.by, want,
                                class(input.data)[1L]))
  }
  if (is.list(input.data)) {
    return(.cellsFromList(input.data, spec, sample.by, count.by, want))
  }
  cli::cli_abort(c(
    "{.arg input.data} has class {.cls {class(input.data)}}, which is not an accepted shape.",
    i = paste("Accepted: a named list of per-sample data frames, a Seurat object,",
              "a SingleCellExperiment, or a bulk long data frame.")
  ))
}

#' @keywords internal
.cellsFromList <- function(input.data, spec, sample.by, count.by, want) {
  if (!length(input.data)) {
    cli::cli_abort("{.arg input.data} is an empty list.")
  }
  flat <- !vapply(input.data, is.data.frame, logical(1L))
  if (any(flat)) {
    cli::cli_abort(c(
      "Every element of {.arg input.data} must be a data frame.",
      x = "Element{cli::qty(sum(flat))}{?s} {.val {which(flat)}} {?is/are} not."
    ))
  }
  if (is.null(sample.by)) {
    nms <- names(input.data)
    if (is.null(nms) || anyNA(nms) || !all(nzchar(nms))) {
      cli::cli_abort(c(
        "A list input must be named, or {.arg sample.by} must name a column.",
        i = "The names identify the samples."
      ))
    }
    if (anyDuplicated(nms)) {
      cli::cli_abort("{.arg input.data} has duplicated names:
                     {.val {unique(nms[duplicated(nms)])}}.")
    }
    cli::cli_inform("Taking sample identity from the {length(input.data)}
                    list name{?s}.")
  }
  keep <- unique(c(spec$clone.call, want, sample.by))
  parts <- lapply(seq_along(input.data), function(i) {
    d <- input.data[[i]]
    .requireColumns(d, spec$clone.call, sprintf("element %d of `input.data`", i))
    if (!is.null(sample.by)) {
      .requireColumns(d, sample.by, sprintf("element %d of `input.data`", i))
    }
    out <- d[, intersect(keep, colnames(d)), drop = FALSE]
    out$.sample <- if (is.null(sample.by)) names(input.data)[i] else as.character(d[[sample.by]])
    out
  })
  cells <- .rbindAligned(parts)
  cells$.count <- 1L
  .cellsOut(cells, spec, count.by, "cells", "scRepertoire list")
}

#' @keywords internal
.cellsFromSingleCell <- function(meta, spec, sample.by, count.by, want, source) {
  if (is.null(sample.by)) {
    cli::cli_abort(c(
      "{.arg sample.by} is required for {source} input.",
      i = "Name the cell-level column holding sample identity."
    ))
  }
  .requireColumns(meta, c(spec$clone.call, sample.by), sprintf("the %s cell metadata", source))
  cells <- meta[, unique(intersect(c(spec$clone.call, want, sample.by), colnames(meta))), drop = FALSE]
  cells$.sample <- as.character(meta[[sample.by]])
  cells$.count <- 1L
  .cellsOut(cells, spec, count.by, "cells", source)
}

#' @keywords internal
.cellsFromBulk <- function(input.data, spec, sample.by, count.by, want) {
  if (is.null(sample.by)) {
    cli::cli_abort(c(
      "{.arg sample.by} is required for a bulk long table.",
      i = "Name the column holding sample identity."
    ))
  }
  if (is.null(count.by)) {
    cli::cli_abort(c(
      "{.arg count.by} is required for a bulk long table.",
      i = "A bulk row is a clone in a sample, not a cell, so its count must be named."
    ))
  }
  .requireColumns(input.data, c(spec$clone.call, sample.by, count.by), "`input.data`")
  cells <- input.data[, unique(intersect(c(spec$clone.call, want, sample.by, count.by),
                                         colnames(input.data))), drop = FALSE]
  cells$.sample <- as.character(input.data[[sample.by]])
  cnt <- input.data[[count.by]]
  if (!is.numeric(cnt)) {
    cli::cli_abort("Count column {.field {count.by}} is {.cls {class(cnt)}}, not numeric.")
  }
  if (anyNA(cnt) || any(!is.finite(cnt))) {
    cli::cli_abort("Count column {.field {count.by}} holds {.val {NA}} or non-finite values.")
  }
  if (any(cnt < 0)) {
    cli::cli_abort(c(
      "Count column {.field {count.by}} holds negative values.",
      i = "A not-sampled cell is encoded by absence from the clone's block, never by a sentinel."
    ))
  }
  if (any(cnt != round(cnt))) {
    cli::cli_abort(c(
      "Count column {.field {count.by}} is not integral.",
      i = "This package models templates or cells, not frequencies. Supply counts and a depth."
    ))
  }
  cells$.count <- as.numeric(cnt)
  .cellsOut(cells, spec, count.by, "total", "bulk long table")
}

#' @keywords internal
.cellsOut <- function(cells, spec, count.by, depth.mode, source) {
  if (depth.mode == "cells" && !is.null(count.by)) {
    cli::cli_abort(c(
      "{.arg count.by} was given, but {source} input counts cells.",
      x = "One row is one cell, so {.val {count.by}} would be read twice.",
      i = "Drop {.arg count.by}, or pass a bulk long table instead."
    ))
  }
  if (!nrow(cells)) {
    cli::cli_abort("{.arg input.data} holds no rows.")
  }
  cells$.id <- as.character(cells[[spec$clone.call]])
  list(cells = cells, depth.mode = depth.mode, source = source)
}

#' Row-bind frames that need not share columns
#'
#' Fills a column absent from one part with `NA`, so a declared column
#' present in only some samples still resolves, and reports nothing: the
#' constancy check downstream is what decides whether that is acceptable.
#'
#' @param parts List of data frames.
#' @return One data frame.
#' @keywords internal
.rbindAligned <- function(parts) {
  nms <- unique(unlist(lapply(parts, colnames), use.names = FALSE))
  parts <- lapply(parts, function(d) {
    miss <- setdiff(nms, colnames(d))
    for (m in miss) d[[m]] <- NA
    d[, nms, drop = FALSE]
  })
  do.call(rbind, c(parts, list(make.row.names = FALSE, stringsAsFactors = FALSE)))
}

#' Abort unless every named column is present
#'
#' @param d A data frame.
#' @param cols Required column names.
#' @param where Human-readable description of `d`.
#' @return `invisible(TRUE)`.
#' @keywords internal
.requireColumns <- function(d, cols, where) {
  miss <- setdiff(cols, colnames(d))
  if (length(miss)) {
    cli::cli_abort(c(
      "Declared column{cli::qty(length(miss))}{?s} {.field {miss}} not in {where}.",
      i = "Available: {.field {colnames(d)}}."
    ))
  }
  invisible(TRUE)
}
