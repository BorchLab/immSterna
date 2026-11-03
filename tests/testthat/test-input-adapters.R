## reason: these tests assert on the object or the abort, not on the cli
## progress lines, which are asserted once in their own test below.
.comb <- function(...) .quiet(combineTrajectories(...))

.scList <- function() {
  m <- .toyCellMeta()
  split(m, m$smp)
}

.scKey <- function(mode = "exact") {
  cloneKey(mode, clone.call = "CTaa", scope.by = "subject")
}

test_that("a named list takes its sample identity from the names", {
  msgs <- testthat::capture_messages(
    tr <- combineTrajectories(.scList(), clone.key = .scKey(), time.by = "day",
                              group.by = "subject", min.timepoints = 1L)
  )
  expect_match(msgs, "list name", all = FALSE)
  expect_match(msgs, "2 rows with no identity", all = FALSE)
  expect_match(msgs, "number of cells per sample", all = FALSE)
  expect_identical(colnames(tr), c("a0", "a30"))
  m <- as.matrix(SummarizedExperiment::assay(tr, "count"))
  ## one row is one cell, so the count is cells carrying that receptor
  expect_identical(m["A|CASSL", "a0"], 2)
  expect_identical(m["A|CASSF", "a30"], 3)
  expect_identical(m["A|CASSY", "a30"], 0)
  ## depth defaults to cells with a usable identity, so the two NA cells
  ## are excluded from the denominator
  expect_identical(as.numeric(SummarizedExperiment::colData(tr)$.depth), c(4, 4))
})

test_that("a list may instead name its sample column", {
  tr <- .quiet(combineTrajectories(.scList(), clone.key = .scKey(), time.by = "day",
                                   sample.by = "smp", min.timepoints = 1L))
  expect_identical(colnames(tr), c("a0", "a30"))
})

test_that("a list without usable names is refused", {
  l <- .scList()
  names(l) <- NULL
  expect_error(
    .comb(l, clone.key = .scKey(), time.by = "day"),
    "must be named"
  )
  names(l) <- c("a0", "a0")
  expect_error(
    .comb(l, clone.key = .scKey(), time.by = "day"),
    "duplicated names"
  )
  l <- list(a0 = .toyCellMeta(), a30 = 1:3)
  expect_error(
    .comb(l, clone.key = .scKey(), time.by = "day"),
    "must be a data frame"
  )
  expect_error(
    .comb(list(), clone.key = .scKey(), time.by = "day"),
    "empty list"
  )
})

test_that("a Seurat object is read from its cell metadata", {
  skip_if_not_installed("SeuratObject")
  m <- .toyCellMeta()
  cnt <- matrix(1L, nrow = 4L, ncol = nrow(m),
                dimnames = list(paste0("gene", 1:4), rownames(m)))
  ## reason: SeuratObject warns that a base matrix is coerced to dgCMatrix,
  ## which is its own business and not a fact about this package.
  so <- suppressWarnings(.quiet(SeuratObject::CreateSeuratObject(counts = cnt, meta.data = m)))
  tr <- .quiet(combineTrajectories(so, clone.key = .scKey(), time.by = "day",
                                   sample.by = "smp", min.timepoints = 1L))
  expect_identical(dim(tr), c(3L, 2L))
  expect_identical(as.matrix(SummarizedExperiment::assay(tr, "count"))["A|CASSL", "a0"], 2)
  expect_identical(
    S4Vectors::metadata(tr)$provenance$config$source, "Seurat"
  )
})

test_that("a SingleCellExperiment is read from its colData", {
  skip_if_not_installed("SingleCellExperiment")
  m <- .toyCellMeta()
  cnt <- matrix(1L, nrow = 4L, ncol = nrow(m),
                dimnames = list(paste0("gene", 1:4), rownames(m)))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = cnt), colData = m
  )
  tr <- .quiet(combineTrajectories(sce, clone.key = .scKey(), time.by = "day",
                                   sample.by = "smp", min.timepoints = 1L))
  expect_identical(dim(tr), c(3L, 2L))
  expect_identical(
    S4Vectors::metadata(tr)$provenance$config$source, "SingleCellExperiment"
  )
})

test_that("single-cell input requires a sample column and refuses a count column", {
  skip_if_not_installed("SingleCellExperiment")
  m <- .toyCellMeta()
  cnt <- matrix(1L, nrow = 2L, ncol = nrow(m),
                dimnames = list(c("g1", "g2"), rownames(m)))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = cnt), colData = m
  )
  expect_error(
    .comb(sce, clone.key = .scKey(), time.by = "day"),
    "sample.by. is required"
  )
  expect_error(
    .comb(.scList(), clone.key = .scKey(), time.by = "day",
                        count.by = "day"),
    "counts cells"
  )
})

test_that("a declared column absent from one list element still resolves", {
  l <- .scList()
  l$a30$subject <- NULL
  ## It is present in one element and missing in the other, so the derived
  ## value is NA for a30 and the scope paste refuses it by name.
  expect_error(
    .comb(l, clone.key = .scKey(), time.by = "day",
                        min.timepoints = 1L),
    "Scope column .*subject.* holds"
  )
  ## Declaring it at sample level is the fix, and it is honoured.
  meta <- data.frame(row.names = c("a0", "a30"), subject = c("A", "A"))
  tr <- .quiet(combineTrajectories(l, clone.key = .scKey(), time.by = "day",
                                   sample.meta = meta, min.timepoints = 1L))
  expect_identical(dim(tr), c(3L, 2L))
})

test_that("a missing identity column is named with what was available", {
  expect_error(
    .comb(.scList(), clone.key = cloneKey("exact", clone.call = "CTstrict"),
                        time.by = "day"),
    "CTstrict.*not in element 1"
  )
})
