#' @importFrom Matrix sparseMatrix drop0
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom utils head
NULL

#' Build a canonical trajectory set
#'
#' Converts any accepted repertoire input into the one internal representation
#' every engine reads: a [TrajectorySet-class] whose rows are clones, whose
#' columns are samples, and which carries continuous time, sequencing depth,
#' grouping and observable scope.
#'
#' @section Depth:
#' `depth.by` is either a column name or one of two reserved words.
#'
#' \describe{
#'   \item{`"cells"`}{The number of rows in the sample carrying a usable
#'     identity. The right denominator for a single-cell frequency, and the
#'     default for single-cell input.}
#'   \item{`"total"`}{The sum of the supplied counts in the sample. Correct
#'     only if the table was not filtered before it arrived, which is why
#'     there is no default for bulk input.}
#' }
#'
#' @section The timepoint filter:
#' The published DecompTCR method keeps clones seen at two or more strictly
#' positive timepoints. It is the default here, and it always reports how many
#' clones  it removed, because a filter that selects on the outcome is a result
#' and not a convenience. `min.timepoints = 1` keeps everything.
#'
#' @param input.data One of: a named list of per-sample data frames, as
#'   returned by `scRepertoire::combineTCR()` or
#'   `scRepertoire::combineBCR()`; a Seurat object; a
#'   `SingleCellExperiment`; or a bulk long `data.frame` with one row per
#'   clone and sample.
#' @param clone.key A specification from [cloneKey()].
#' @param time.by Name of the column holding continuous time. Never binned.
#' @param sample.meta Optional sample-level `data.frame`, keyed by
#'   `rownames()` or by `sample.by` if that names one of its columns.
#' @param sample.by Name of the column holding sample identity. Optional
#'   for a named list, where the names are used. Required otherwise.
#' @param depth.by A column name, `"cells"` or `"total"`. See Depth.
#' @param group.by Names of columns defining grouping, outermost first.
#'   Carried through for downstream tests. The package never interprets
#'   them.
#' @param floor.by Optional name of a column holding a per-sample detection
#'   floor, below which a count could not have been reported.
#' @param count.by Name of the count column. Required for bulk input,
#'   refused for single-cell input where one row is one cell.
#' @param clone.annotations Optional `data.frame` of per-clone annotation,
#'   joined on `clone.key`'s identity column plus any scope columns it
#'   carries. Per-clone, because an annotation such as a sorted subset is a
#'   property of the clone and not of the sample.
#' @param min.timepoints Minimum number of distinct timepoints at which a
#'   clone must be observed with a positive count.
#'
#' @return A [TrajectorySet-class].
#'
#' @examples
#' bulk <- data.frame(
#'   sample  = rep(c("a0", "a30", "b0", "b30"), each = 3),
#'   subject = rep(c("A", "A", "B", "B"), each = 3),
#'   day     = rep(c(0, 30, 0, 30), each = 3),
#'   junction_aa = rep(c("CASSL", "CASSF", "CASSY"), times = 4),
#'   count   = c(5, 0, 2, 9, 1, 0, 4, 4, 0, 0, 7, 3)
#' )
#' tr <- combineTrajectories(
#'   bulk,
#'   clone.key = cloneKey("exact", clone.call = "junction_aa", scope.by = "subject"),
#'   time.by   = "day",
#'   sample.by = "sample",
#'   depth.by  = "total",
#'   group.by  = "subject",
#'   count.by  = "count",
#'   min.timepoints = 1L
#' )
#' tr
#' @export
combineTrajectories <- function(input.data,
                                clone.key,
                                time.by,
                                sample.meta = NULL,
                                sample.by = NULL,
                                depth.by = NULL,
                                group.by = NULL,
                                floor.by = NULL,
                                count.by = NULL,
                                clone.annotations = NULL,
                                min.timepoints = 2L) {
  cl <- match.call()
  spec <- .checkCloneKey(clone.key)
  time.by <- .oneName(time.by, "time.by")
  if (!is.null(sample.by)) sample.by <- .oneName(sample.by, "sample.by")
  if (!is.null(floor.by)) floor.by <- .oneName(floor.by, "floor.by")
  if (!is.null(count.by)) count.by <- .oneName(count.by, "count.by")
  if (!is.null(group.by) && (!is.character(group.by) || anyNA(group.by))) {
    cli::cli_abort("{.arg group.by} must be a character vector of column names, or NULL.")
  }
  min.timepoints <- .oneCount(min.timepoints, "min.timepoints")
  if (!is.null(sample.meta) && !is.data.frame(sample.meta)) {
    sample.meta <- as.data.frame(sample.meta)
  }

  ## Columns that may be resolved at row level, so the adapters carry only
  ## what was asked for rather than every column of a wide object.
  depth.col <- if (!is.null(depth.by) && !depth.by %in% .DEPTH_LITERALS) depth.by else NULL
  want <- unique(c(spec$clone.call, spec$scope.by, time.by, group.by,
                   floor.by, depth.col, count.by))

  tab <- .asCellTable(input.data, spec, sample.by, count.by, want)
  cells <- tab$cells

  ## Missing identity.
  bad.id <- is.na(cells$.id) | !nzchar(cells$.id)
  if (any(bad.id)) {
    if (identical(spec$mode, "column")) {
      cli::cli_abort(c(
        "{sum(bad.id)} of {nrow(cells)} rows have no lineage id in {.field {spec$clone.call}}.",
        x = 'Refused under {.code mode = "column"}.',
        i = "Unconnected sequences are singleton lineages. Give them ids, or use `callLineages()`."
      ))
    }
    cli::cli_inform("Dropping {sum(bad.id)} row{?s} with no identity in {.field {spec$clone.call}}.")
    cells <- cells[!bad.id, , drop = FALSE]
    if (!nrow(cells)) cli::cli_abort("Every row had a missing identity.")
  }

  samples <- unique(cells$.sample)
  si <- match(cells$.sample, samples)
  meta.idx <- .metaIndex(sample.meta, sample.by, samples)

  resolve <- function(nm, arg) {
    .sampleColumn(nm, arg, cells, si, samples, sample.meta, meta.idx)
  }
  time <- resolve(time.by, "time.by")
  if (!is.numeric(time)) {
    cli::cli_abort(c(
      "Time column {.field {time.by}} is {.cls {class(time)}}, not numeric.",
      i = "Time is continuous here and is never binned, so it cannot be a factor or a label."
    ))
  }
  if (anyNA(time) || any(!is.finite(time))) {
    cli::cli_abort("Time column {.field {time.by}} holds {.val {NA}} or non-finite values.")
  }

  scope <- lapply(spec$scope.by, resolve, arg = "clone.key$scope.by")
  names(scope) <- spec$scope.by
  groups <- lapply(group.by, resolve, arg = "group.by")
  names(groups) <- group.by
  floor <- if (is.null(floor.by)) NULL else resolve(floor.by, "floor.by")

  ## Observable scope.
  block <- if (length(scope)) {
    .pasteChecked(scope, spec$sep, "clone.key$scope.by")
  } else {
    rep("all", length(samples))
  }
  .checkSepFree(cells$.id, spec$sep, spec$clone.call)
  key <- if (length(scope)) paste0(block[si], spec$sep, cells$.id) else cells$.id
  keys <- unique(key)
  ci <- match(key, keys)

  if (identical(spec$mode, "column") && length(scope)) {
    nb <- tapply(block[si], cells$.id, function(z) length(unique(z)))
    crossed <- names(nb)[nb > 1L]
    if (length(crossed)) {
      cli::cli_abort(c(
        "{length(crossed)} lineage id{?s} appear{?s/} under more than one scope.",
        x = "For example: {.val {utils::head(crossed, 3)}}.",
        i = "Lineages were called across {.field {paste(spec$scope.by, collapse = ' + ')}}, which the scope declares closed.",
        i = "Either call lineages within each scope, or drop those columns from `scope.by`."
      ))
    }
  }

  cnt <- Matrix::sparseMatrix(
    i = ci, j = si, x = cells$.count,
    dims = c(length(keys), length(samples)),
    dimnames = list(keys, samples)
  )
  cnt <- Matrix::drop0(cnt)

  depth <- .resolveDepth(depth.by, tab$depth.mode, cnt, si, samples,
                         cells, sample.meta, meta.idx)

  ## Distinct timepoints at which a clone was seen, over the collapsed time
  ## axis, so two tissues drawn on one day count once.
  tlev <- sort(unique(time))
  tind <- Matrix::sparseMatrix(i = seq_along(samples), j = match(time, tlev),
                               x = 1, dims = c(length(samples), length(tlev)))
  pat <- cnt
  pat@x <- rep(1, length(pat@x))
  nTime <- as.integer(Matrix::rowSums((pat %*% tind) > 0))
  nObs <- as.integer(Matrix::rowSums(pat))

  first <- match(seq_along(keys), ci)
  clone.block <- block[si][first]
  clone.id <- cells$.id[first]
  clone.scope <- lapply(scope, function(v) v[si][first])

  rd <- data.frame(
    .block = clone.block,
    id = clone.id,
    nTimepoints = nTime,
    nObserved = nObs,
    totalCount = as.numeric(Matrix::rowSums(cnt)),
    row.names = keys,
    stringsAsFactors = FALSE
  )
  colnames(rd)[2L] <- spec$clone.call
  if (!is.null(clone.annotations)) {
    rd <- .joinCloneAnnotations(rd, clone.annotations, spec, clone.scope)
  }

  cd <- data.frame(row.names = samples, stringsAsFactors = FALSE)
  cd[[time.by]] <- time
  cd$.depth <- depth
  cd$.block <- block
  for (nm in names(scope)) cd[[nm]] <- scope[[nm]]
  for (nm in names(groups)) cd[[nm]] <- groups[[nm]]
  if (!is.null(floor.by)) cd[[floor.by]] <- floor
  if (!is.null(sample.meta)) {
    carry <- setdiff(colnames(sample.meta), colnames(cd))
    for (nm in carry) cd[[nm]] <- sample.meta[[nm]][meta.idx]
  }

  keep <- nTime >= min.timepoints
  cli::cli_inform(c(
    "v" = "{length(keys)} clone{?s} over {length(samples)} sample{?s}, {length(cnt@x)} positive observation{?s}.",
    "i" = paste0("{sum(keep)} clone{?s} kept at {.code min.timepoints = ", min.timepoints,
                 "}, {sum(!keep)} removed.")
  ))
  if (!any(keep)) {
    cli::cli_abort(c(
      "No clone reaches {.code min.timepoints = {min.timepoints}}.",
      i = "The most any clone reaches is {max(nTime)}."
    ))
  }
  cnt <- cnt[keep, , drop = FALSE]
  rd <- rd[keep, , drop = FALSE]

  ord <- order(cd[[time.by]], rownames(cd))
  cnt <- cnt[, ord, drop = FALSE]
  cd <- cd[ord, , drop = FALSE]

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(count = cnt), colData = cd, rowData = rd
  )
  S4Vectors::metadata(se) <- list(
    provenance = .provenance(
      call = cl,
      config = list(
        clone.key = unclass(spec), time.by = time.by, sample.by = sample.by,
        depth.by = depth.by, depth.mode = tab$depth.mode, group.by = group.by,
        floor.by = floor.by, count.by = count.by,
        min.timepoints = min.timepoints, source = tab$source,
        n.clone.in = length(keys), n.clone.kept = sum(keep)
      ),
      seed = NA_integer_
    )
  )
  methods::new("TrajectorySet", se,
    timeVar = time.by,
    depthVar = ".depth",
    floorVar = if (is.null(floor.by)) NA_character_ else floor.by,
    groupVars = if (is.null(group.by)) character(0L) else group.by,
    blockVar = ".block",
    cloneKeySpec = unclass(spec),
    methodVersion = .methodVersion("trajectory.set")
  )
}

#' Resolve sequencing depth
#'
#' @inheritParams combineTrajectories
#' @param depth.mode Default depth specification for this input shape.
#' @param cnt The count matrix, before any clone filter.
#' @param si Integer sample index per row of `cells`.
#' @param samples Sample names, in column order.
#' @param cells The flat count table.
#' @param meta.idx Row of `sample.meta` for each sample.
#' @return A positive numeric vector, one entry per sample.
#' @keywords internal
.resolveDepth <- function(depth.by, depth.mode, cnt, si, samples, cells,
                          sample.meta, meta.idx) {
  if (is.null(depth.by)) {
    if (!identical(depth.mode, "cells")) {
      cli::cli_abort(c(
        "{.arg depth.by} is required for this input.",
        i = 'Name a column, or use {.val total} to sum the supplied counts per sample.',
        x = "Deriving it silently would be wrong the moment the table had been filtered."
      ))
    }
    depth.by <- "cells"
    cli::cli_inform('Taking depth from the number of cells per sample ({.code depth.by = "cells"}).')
  }
  if (depth.by %in% .DEPTH_LITERALS) {
    if (!is.null(sample.meta) && depth.by %in% colnames(sample.meta)) {
      cli::cli_abort(c(
        "{.val {depth.by}} is a reserved depth specification but is also a column of {.arg sample.meta}.",
        i = "Rename the column."
      ))
    }
    d <- switch(depth.by,
      cells = {
        if (!identical(depth.mode, "cells")) {
          cli::cli_abort('{.code depth.by = "cells"} needs single-cell input, where one row is one cell.')
        }
        as.numeric(tabulate(si, nbins = length(samples)))
      },
      total = as.numeric(Matrix::colSums(cnt))
    )
  } else {
    d <- .sampleColumn(depth.by, "depth.by", cells, si, samples, sample.meta, meta.idx)
    if (!is.numeric(d)) {
      cli::cli_abort("Depth column {.field {depth.by}} is {.cls {class(d)}}, not numeric.")
    }
  }
  if (anyNA(d) || any(!is.finite(d)) || any(d <= 0)) {
    bad <- samples[is.na(d) | !is.finite(d) | d <= 0]
    cli::cli_abort(c(
      "Depth must be positive and finite for every sample.",
      x = "Offending sample{?s}: {.val {utils::head(bad, 5)}}.",
      i = "A sample with no depth was not sequenced, so it cannot carry a measured zero."
    ))
  }
  d
}
