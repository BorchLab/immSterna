## Machinery for the two house rules that are greps over the sources.
##
## Kept in a helper rather than in the test file so the checkers can be
## pointed at a planted file. A grep guard that has never been shown to
## fire is indistinguishable from a grep guard with a broken pattern.

#' The package source tree, or NULL when it is not reachable
#'
#' `devtools::test()` runs from `<pkg>/tests/testthat`, so `R/` and `man/`
#' sit two directories up and these guards bite. `R CMD check` runs the
#' same tests against an installed copy with no sources beside them, and
#' there they cannot run at all. `make green` runs both, so the test step
#' is where the rule is enforced; the check step skips it and says so.
#' Is this directory immSterna's source tree?
#'
#' A predicate of its own, so it can be shown to reject the one thing it
#' has to reject. An INSTALLED package looks almost identical: it has
#' `<lib>/immSterna/DESCRIPTION` and an `<lib>/immSterna/R/`. What it does
#' not have is `.R` files in there, only the lazy-load database
#' (`immSterna`, `immSterna.rdb`, `immSterna.rdx`). Testing for the
#' directory alone matched it, and the greps then FAILED rather than
#' skipping: zero files scanned, and the assertions that check the scanner
#' looked at anything fired. That is the layout
#' `covr::package_coverage()` and `tools::testInstalledPackage()` run the
#' tests from, so it is CI that would have broken, not a developer run.
.isPkgSource <- function(d) {
  dcf <- file.path(d, "DESCRIPTION")
  if (!file.exists(dcf)) return(FALSE)
  if (!length(list.files(file.path(d, "R"), pattern = "[.][Rr]$"))) {
    return(FALSE)
  }
  nm <- tryCatch(unname(read.dcf(dcf, "Package")[1L, 1L]),
                 error = function(e) NA_character_)
  identical(nm, "immSterna")
}

.pkgSource <- function() {
  d <- normalizePath(getwd(), mustWork = FALSE)
  for (i in 1:6) {
    if (.isPkgSource(d)) return(d)
    p <- dirname(d)
    if (identical(p, d)) break
    d <- p
  }
  NULL
}

#' Every place a condition is silenced or a missing value dropped
#'
#' Returns one row per site with whether a reason is stated for it.
#'
#' @param files Paths to R sources.
#' @param window How many lines above the site a `reason:` comment may
#'   sit. Every annotation in this package puts it within four lines of
#'   the call it explains, so six is the band and not a license.
.suppressionSites <- function(files, window = 6L) {
  ## Every form that silences a condition or drops a missing value, not
  ## only the four this package happens to use today. The guard exists so
  ## that a future tidy-up breaks loudly, and a tidy-up that replaces
  ## `tryCatch(expr, error = function(e) NULL)` with `try(expr, silent =
  ## TRUE)` would otherwise remove the site and its `reason:` comment
  ## together with nothing to say so. None of `try`, `withCallingHandlers`,
  ## `options(warn = )` or the `T` spelling appears in `R/` today; they are
  ## here because the next edit is what this is for.
  ##
  ## `T\\b` and not `T`, so `TRUE` is not matched twice. `\\btry\\s*\\(` and
  ## not `try`, so `tryCatch(` is one site rather than two.
  pat <- paste(
    "na\\.rm\\s*=\\s*(TRUE|T\\b)",
    "tryCatch",
    "\\btry\\s*\\(",
    "withCallingHandlers",
    "suppressWarnings",
    "suppressMessages",
    ## `.*`, not `[^)]*`: a nested call closes a paren of its own, so
    ## `options(digits = getOption("digits"), warn = 2)` scanned clean
    ## under the restrictive form.
    "options\\s*\\(.*\\bwarn\\s*=",
    sep = "|")
  rows <- lapply(files, function(f) {
    txt <- readLines(f, warn = FALSE)
    ## A comment that merely names one of these is documentation. The
    ## rule is about calls, so whole-line comments are blanked before
    ## looking for one, while the untouched text is what the reason is
    ## searched in.
    code <- sub("^[[:space:]]*#.*$", "", txt)
    hit <- grep(pat, code, perl = TRUE)
    if (!length(hit)) return(NULL)
    data.frame(
      file = basename(f),
      line = hit,
      stated = vapply(hit, function(i) {
        any(grepl("reason:", txt[seq.int(max(1L, i - window), i)],
                  fixed = TRUE))
      }, logical(1L)),
      code = trimws(txt[hit]),
      stringsAsFactors = FALSE
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (!length(rows)) {
    return(data.frame(file = character(), line = integer(),
                      stated = logical(), code = character(),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

#' Every place the sources name a clinical unit they must not know about
#'
#' The package knows about clones and a user-named grouping column.
#' Anything that reads a clone-level result as evidence about the person a
#' clone came from is a downstream claim, and the vocabulary is where that
#' slip starts.
.boundaryHits <- function(files) {
  rows <- lapply(files, function(f) {
    txt <- readLines(f, warn = FALSE)
    hit <- grep("patient", txt, ignore.case = TRUE)
    if (!length(hit)) return(NULL)
    data.frame(file = basename(f), line = hit, text = trimws(txt[hit]),
               stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (!length(rows)) {
    return(data.frame(file = character(), line = integer(),
                      text = character(), stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}
