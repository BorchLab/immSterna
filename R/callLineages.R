#' @importFrom stats setNames
NULL

#' Call B-cell lineages before building trajectories
#'
#' A lineage's name is `scope_V_J_Llength_hash`, where the hash is taken
#' over that lineage's sorted unique junctions. Two consequences follow,
#' and both are tested. The same repertoire in a different row order gives
#' byte-identical names, so a lineage can be followed across runs. And a
#' singleton is a lineage like any other, named the same way, rather than
#' an `NA` that a later `paste()` would merge with every other `NA`.
#'
#' `V`, `J` and the length appear only when they are constant inside the
#' lineage and are written `*` when they are not, so a lineage spanning
#' two J genes says so in its own name.
#'
#' @param input.data A `data.frame`, a list of them, a `Seurat` object or
#'   a `SingleCellExperiment`.
#' @param junction.by,v.by,j.by Columns holding the junction sequence and
#'   the V and J calls. Declared, never inferred.
#' @param scope.by Columns inside which lineages are called separately,
#'   typically the subject. Every timepoint inside a scope is pooled
#'   before clustering.
#' @param method `"scoper"` calls `scoper::hierarchicalClones()`.
#'   `"scRepertoire"` calls `scRepertoire::clonalCluster()`.
#'   `"identical"` groups exact matches only, which is not lineage calling
#'   and is here as the comparator that shows what lineage calling buys.
#' @param threshold Distance threshold for `"scoper"`. `NULL` estimates it
#'   with `shazam::findThreshold()` and reports what it found.
#' @param linkage Linkage for `"scoper"`. Single is refused.
#' @param column Name of the column to write.
#' @param ... Passed to the clustering function.
#' @return `input.data` with `column` added.
#' @examples
#' d <- data.frame(
#'   subject = "A",
#'   junction = c("TGTGCGAGAG", "TGTGCGAGAG", "TGTGCGAGAC", "TGTTTTAGAG"),
#'   v = c("IGHV1-2", "IGHV1-2", "IGHV1-2", "IGHV3-23"),
#'   j = "IGHJ4"
#' )
#' callLineages(d, junction.by = "junction", v.by = "v", j.by = "j",
#'              scope.by = "subject", method = "identical")$lineage
#' @export
callLineages <- function(input.data,
                         junction.by,
                         v.by,
                         j.by,
                         scope.by = NULL,
                         method = c("scoper", "scRepertoire", "identical"),
                         threshold = NULL,
                         linkage = c("average", "complete"),
                         column = "lineage", ...) {
  method <- match.arg(method)
  junction.by <- .oneName(junction.by, "junction.by")
  v.by <- .oneName(v.by, "v.by")
  j.by <- .oneName(j.by, "j.by")
  column <- .oneName(column, "column")
  if (identical(linkage, "single")) {
    cli::cli_abort(c(
      "{.arg linkage} must not be {.val single}.",
      i = "Single linkage chains: one intermediate sequence merges two
           lineages that are nowhere near each other. It is
           {.pkg scoper}'s own default, which is why this is an error
           rather than a warning."
    ))
  }
  linkage <- match.arg(linkage)
  if (!is.null(scope.by)) {
    scope.by <- vapply(scope.by, .oneName, character(1L), "scope.by")
  }
  if (identical(method, "scRepertoire")) .checkScRepertoire()

  tab <- .lineageTable(input.data, c(junction.by, v.by, j.by, scope.by))
  n <- nrow(tab)
  if (!n) cli::cli_abort("{.arg input.data} has no rows.")
  bad <- which(is.na(tab[[junction.by]]) | !nzchar(tab[[junction.by]]))
  if (length(bad)) {
    cli::cli_abort(c(
      "{length(bad)} row{?s} ha{?s/ve} no junction sequence.",
      i = "A row with no sequence cannot be placed in a lineage. Drop
           those rows, or supply the column that does hold the sequence."
    ))
  }

  scope <- if (length(scope.by)) {
    .pasteChecked(lapply(scope.by, function(s) as.character(tab[[s]])), "|",
                  "scope.by")
  } else {
    rep("all", n)
  }

  ## Pooled inside each scope, across every timepoint.
  parts <- split(seq_len(n), scope)
  cli::cli_inform(c(
    "i" = "Calling lineages with {.val {method}} over {length(parts)}
           scope{?s}, pooling every timepoint inside each."
  ))
  member <- integer(n)
  offset <- 0L
  for (idx in parts) {
    g <- .lineageCluster(method, tab[idx, , drop = FALSE], junction.by, v.by,
                         j.by, threshold, linkage, ...)
    member[idx] <- g + offset
    offset <- offset + max(g)
  }

  lineage <- .lineageNames(member, scope, tab[[junction.by]], tab[[v.by]],
                           tab[[j.by]])
  cli::cli_inform(c(
    "v" = "{n} sequence{?s} in {length(unique(lineage))} lineage{?s};
           {sum(table(lineage) == 1L)} singleton{?s}."
  ))
  .lineageWrite(input.data, tab, lineage, column, method)
}

#' Refuse a `scRepertoire` old enough to read BCR chains wrongly
#'
#' In 2.6.2 `clonalCluster()` answers `chain = "both"` with a hardcoded
#' `c("TRA", "TRB")`, which is `combineBCR()`'s default path, so BCR data
#' reads D as J in the heavy slot and C as J in the light slot and the
#' `use.J` filter is corrupted. Confirmed by reading the installed source
#' rather than the changelog.
#'
#' The check fires here and not in [combineTrajectories()]. That function
#' reads a column it did not create and cannot know which call produced
#' it, so gating there would be guessing.
#'
#' @return `invisible(TRUE)`, or an error.
#' @keywords internal
.checkScRepertoire <- function() {
  .needs("scRepertoire", "call lineages with clonalCluster()")
  v <- utils::packageVersion("scRepertoire")
  if (v <= package_version("2.6.2")) {
    cli::cli_abort(c(
      "{.pkg scRepertoire} {.val {as.character(v)}} reads BCR chains wrongly.",
      x = "In this version {.fn clonalCluster} answers {.code chain = \"both\"}
           with a hardcoded {.val {c(\"TRA\", \"TRB\")}}, which is
           {.fn combineBCR}'s default path, so D is read as J in the heavy
           slot and C as J in the light slot.",
      i = "Update past 2.6.2, or use {.code method = \"scoper\"}."
    ))
  }
  invisible(TRUE)
}

#' Cluster one scope's sequences into lineages
#'
#' @param method,threshold,linkage As in [callLineages()].
#' @param d One scope's rows.
#' @param junction.by,v.by,j.by Column names.
#' @param ... Passed through.
#' @return An integer group per row, from 1.
#' @keywords internal
.lineageCluster <- function(method, d, junction.by, v.by, j.by, threshold,
                            linkage, ...) {
  ord <- order(as.character(d[[v.by]]), as.character(d[[j.by]]),
               as.character(d[[junction.by]]), method = "radix")
  g <- .lineageClusterOrdered(method, d[ord, , drop = FALSE], junction.by,
                              v.by, j.by, threshold, linkage, ...)
  out <- integer(nrow(d))
  out[ord] <- g
  out
}

#' Cluster rows that are already in canonical order
#'
#' @inheritParams .lineageCluster
#' @return An integer group per row, from 1.
#' @keywords internal
.lineageClusterOrdered <- function(method, d, junction.by, v.by, j.by,
                                   threshold, linkage, ...) {
  switch(method,
    identical = {
      key <- paste(d[[v.by]], d[[j.by]], d[[junction.by]], sep = "\r")
      as.integer(factor(key, levels = unique(key)))
    },
    scoper = {
      .needs("scoper", "call lineages with hierarchicalClones()")
      db <- data.frame(sequence_id = as.character(seq_len(nrow(d))),
                       junction = as.character(d[[junction.by]]),
                       v_call = as.character(d[[v.by]]),
                       j_call = as.character(d[[j.by]]),
                       locus = "IGH",
                       stringsAsFactors = FALSE)
      th <- threshold
      if (is.null(th)) th <- .lineageThreshold(db)
      ## reason: scoper prints progress and warns about sequences it
      ## cannot place in a V-J group. Both are its normal operation on real
      ## data and neither changes the clustering returned here.
      res <- suppressWarnings(suppressMessages(scoper::hierarchicalClones(
        db, threshold = th, method = "nt", linkage = linkage,
        junction = "junction", v_call = "v_call", j_call = "j_call",
        locus = "locus", only_heavy = FALSE, cell_id = NULL,
        summarize_clones = FALSE, seq_id = "sequence_id", ...
      )))
      out <- as.data.frame(res)
      back <- match(db$sequence_id, out$sequence_id)
      if (anyNA(back)) {
        cli::cli_abort(c(
          "{sum(is.na(back))} sequence{?s} came back from {.pkg scoper}
           without a lineage.",
          i = "Every input sequence has to be placed, since a dropped one
               would silently leave the trajectory table short."
        ))
      }
      cid <- as.character(out$clone_id)[back]
      as.integer(factor(cid, levels = unique(cid)))
    },
    scRepertoire = .lineageScRepertoire(d, junction.by, v.by, j.by, ...)
  )
}

#' Estimate a distance threshold, and say what was found
#'
#' @param db A data frame with `junction`, `v_call` and `j_call`.
#' @return A single number.
#' @keywords internal
.lineageThreshold <- function(db) {
  .needs("shazam", "estimate a lineage distance threshold")
  ## reason: distToNearest warns once for every sequence with no
  ## neighbor in its own V-J group, which is ordinary on a sparse
  ## repertoire and is not a condition the caller can act on.
  dn <- suppressWarnings(suppressMessages(shazam::distToNearest(
    db[, setdiff(colnames(db), "sequence_id"), drop = FALSE],
    sequenceColumn = "junction", vCallColumn = "v_call",
    jCallColumn = "j_call", model = "ham", normalize = "len",
    locusColumn = "locus", onlyHeavy = FALSE, cellIdColumn = NULL
  )))
  d <- dn$dist_nearest[!is.na(dn$dist_nearest)]
  if (length(d) < 30L) {
    cli::cli_abort(c(
      "Only {length(d)} sequence{?s} ha{?s/ve} a nearest neighbor, too few
       to estimate a threshold.",
      i = "Supply {.arg threshold} directly. A threshold guessed from a
           handful of distances is not an estimate."
    ))
  }
  ## reason: findThreshold warns and returns NULL when the distance
  ## distribution has no detectable valley. That case is the abort just
  ## below, so the warning would duplicate a message the caller gets.
  th <- suppressWarnings(suppressMessages(
    shazam::findThreshold(d, method = "density")))
  val <- if (is.null(th)) NA_real_ else methods::slot(th, "threshold")
  if (!is.finite(val)) {
    cli::cli_abort(c(
      "{.fn shazam::findThreshold} found no threshold in these distances.",
      i = "Supply {.arg threshold} directly, or inspect the
           distance-to-nearest distribution first."
    ))
  }
  cli::cli_inform(c(
    "i" = "Threshold estimated at {.val {signif(val, 4)}} from
           {length(d)} nearest-neighbor distance{?s}
           ({.fn shazam::findThreshold}, density method).",
    " " = "It was not supplied, so it is an estimate and belongs in the
           write-up with the rest of the settings."
  ))
  val
}

#' Cluster with `scRepertoire`
#'
#' @inheritParams .lineageCluster
#' @return An integer group per row, from 1.
#' @keywords internal
.lineageScRepertoire <- function(d, junction.by, v.by, j.by, ...) {
  cli::cli_abort(c(
    "{.val scRepertoire} lineage calling is not wired up in this version.",
    i = "{.fn clonalCluster} takes a combined repertoire object rather than
         a sequence table, so it needs its own adapter.",
    i = "Use {.code method = \"scoper\"}."
  ))
}

#' Pull the declared columns out of whatever shape they arrived in
#'
#' @param input.data The user's object.
#' @param want Column names.
#' @return A `data.frame` of those columns, carrying a `shape` attribute
#'   and, for a list, the element sizes needed to write the answer back.
#' @keywords internal
.lineageTable <- function(input.data, want) {
  want <- unique(want)
  stamp <- function(d, shape, sizes = NULL) {
    d <- as.data.frame(d[, want, drop = FALSE], stringsAsFactors = FALSE)
    attr(d, "shape") <- shape
    attr(d, "sizes") <- sizes
    d
  }
  if (is(input.data, "TrajectorySet")) {
    cli::cli_abort(c(
      "{.arg input.data} is a {.cls TrajectorySet}.",
      i = "Lineages are called before trajectories are built, not after.
           Call them on the sequences, then pass the lineage column to
           {.fn cloneKey} as {.code mode = \"column\"}."
    ))
  }
  if (is.data.frame(input.data)) {
    .requireColumns(input.data, want, "{.arg input.data}")
    return(stamp(input.data, "data.frame"))
  }
  if (inherits(input.data, "Seurat")) {
    ## reason: slot() reads meta.data without needing SeuratObject's `[[`
    ## method, so no dependency on a Suggests package is taken here.
    md <- methods::slot(input.data, "meta.data")
    .requireColumns(md, want, "the Seurat object's metadata")
    return(stamp(md, "Seurat"))
  }
  if (inherits(input.data, "SummarizedExperiment")) {
    cd <- as.data.frame(SummarizedExperiment::colData(input.data))
    .requireColumns(cd, want, "{.fn colData}")
    return(stamp(cd, "SummarizedExperiment"))
  }
  if (is.list(input.data)) {
    ok <- vapply(input.data, is.data.frame, logical(1L))
    if (!all(ok)) {
      cli::cli_abort(c(
        "{sum(!ok)} element{?s} of {.arg input.data} {?is/are} not a data frame.",
        x = "Element{cli::qty(sum(!ok))}{?s} {.val {which(!ok)}}."
      ))
    }
    for (i in seq_along(input.data)) {
      .requireColumns(input.data[[i]], want,
                      sprintf("element %d of {.arg input.data}", i))
    }
    sizes <- vapply(input.data, nrow, integer(1L))
    flat <- do.call(rbind, lapply(input.data, function(d) {
      as.data.frame(d[, want, drop = FALSE], stringsAsFactors = FALSE)
    }))
    return(stamp(flat, "list", sizes))
  }
  cli::cli_abort(c(
    "{.arg input.data} is {.cls {class(input.data)}}, which is not a shape
     this function reads.",
    i = "Supply a data frame, a list of them, a {.cls Seurat} or a
         {.cls SingleCellExperiment}."
  ))
}

#' Name each lineage by its own contents
#'
#' @param member Integer lineage index per row.
#' @param scope Scope per row.
#' @param junction,v,j Sequence and gene calls per row.
#' @param width Hex characters of hash to keep.
#' @return A character vector of lineage names, one per row.
#' @keywords internal
.lineageNames <- function(member, scope, junction, v, j, width = 16L) {
  .needs("digest", "name lineages by their contents")
  junction <- as.character(junction)
  parts <- split(seq_along(member), member)
  nm <- vapply(parts, function(idx) {
    js <- sort(unique(junction[idx]))
    h <- substr(digest::digest(paste(js, collapse = "\n"), algo = "sha1"),
                1L, width)
    ## A gene or a length appears only when it is constant inside the
    ## lineage, so a lineage spanning two J genes says so in its name.
    one <- function(z) {
      u <- unique(as.character(z[idx]))
      if (length(u) == 1L) u else "*"
    }
    len <- {
      u <- unique(nchar(junction[idx]))
      if (length(u) == 1L) as.character(u) else "*"
    }
    paste0(scope[idx[1L]], "_", one(v), "_", one(j), "_L", len, "_", h)
  }, character(1L))

  dup <- anyDuplicated(nm)
  if (dup > 0L) {
    cli::cli_abort(c(
      "Two different lineages were given the same name.",
      x = "Name {.val {nm[dup]}}.",
      i = "This is a hash collision. Raise the hash width."
    ))
  }
  unname(nm[as.character(member)])
}

#' Write the lineage column back into the shape it came from
#'
#' @param input.data The user's object.
#' @param tab Output of [.lineageTable()].
#' @param lineage The names, one per row.
#' @param column Column to write.
#' @param method The method used, for the stamp.
#' @return `input.data`, with the column added.
#' @keywords internal
.lineageWrite <- function(input.data, tab, lineage, column, method) {
  shape <- attr(tab, "shape")
  present <- switch(shape,
    data.frame = column %in% colnames(input.data),
    Seurat = column %in% colnames(methods::slot(input.data, "meta.data")),
    SummarizedExperiment =
      column %in% colnames(SummarizedExperiment::colData(input.data)),
    list = any(vapply(input.data, function(d) column %in% colnames(d),
                      logical(1L)))
  )
  if (present) {
    cli::cli_abort(c(
      "Column {.field {column}} already exists.",
      i = "Overwriting it would destroy a lineage call that something else
           may already be keyed on. Pass a different {.arg column}."
    ))
  }

  out <- switch(shape,
    data.frame = {
      input.data[[column]] <- lineage
      input.data
    },
    Seurat = {
      md <- methods::slot(input.data, "meta.data")
      md[[column]] <- lineage
      methods::slot(input.data, "meta.data") <- md
      input.data
    },
    SummarizedExperiment = {
      SummarizedExperiment::colData(input.data)[[column]] <- lineage
      input.data
    },
    list = {
      sizes <- attr(tab, "sizes")
      split.at <- split(lineage, rep(seq_along(sizes), sizes))
      for (i in seq_along(input.data)) {
        input.data[[i]][[column]] <- split.at[[as.character(i)]]
      }
      input.data
    }
  )
  attr(out, "method_version") <- .methodVersion(
    if (identical(method, "scoper")) "lineage.scoper" else "lineage.immapex"
  )
  out
}
