## Regenerate the frozen regression fixtures. Human-run, never automatic.
##
## `make refreeze` calls this. It is deliberately outside `make green`,
## because a target that regenerates the thing it is being compared
## against cannot detect a regression, and a build that silently refreezes
## is a build with no regression test in it at all.
##
## Run this only when a statistic changed on purpose. Then bump that
## statistic's entry in `.METHOD_VERSIONS`, run this, and say what moved
## in NEWS.md. The regression test fails until all three are done, which
## is the intent.

if (!requireNamespace("pkgload", quietly = TRUE)) {
  stop("refreezing needs pkgload, to load the sources being frozen")
}
pkgload::load_all(".", quiet = TRUE, export_all = TRUE)

## One recipe, shared with the test. See tests/testthat/helper-regression.R.
source(file.path("tests", "testthat", "helper-regression.R"))

out <- file.path("tests", "testthat", .REGRESSION_PATH)
old <- if (file.exists(out)) readRDS(out) else NULL

cat("Building the fixture. About two seconds of fitting.\n")
new <- .regressionTables()

## The one escape, which has to be stated out loud rather than defaulted.
##
## It used to be implemented as `old <- NULL`, which also skipped the
## "What is changing" diff. So the override, whose own instruction is to
## say in NEWS.md why the change cannot move a cited number, removed the
## only output showing whether a number moved: the operator was asked to
## assert something and then shown nothing. It now suppresses the refusal
## and nothing else.
force.unbumped <- identical(Sys.getenv("IMMSTERNA_REFREEZE_UNBUMPED"), "yes")
if (force.unbumped) {
  cat("\nIMMSTERNA_REFREEZE_UNBUMPED=yes: an unbumped stamp will not stop",
      "\nthe write. The diff below is what you are asserting about.\n")
}

if (!is.null(old)) {
  cat("\nWhat is changing:\n")
  for (nm in union(names(old), names(new))) {
    if (!nm %in% names(old)) {
      cat(sprintf("  + %-18s new\n", nm))
    } else if (!nm %in% names(new)) {
      cat(sprintf("  - %-18s gone\n", nm))
    } else if (isTRUE(all.equal(old[[nm]], new[[nm]]))) {
      cat(sprintf("    %-18s unchanged\n", nm))
    } else {
      d <- all.equal(old[[nm]], new[[nm]])
      cat(sprintf("  ! %-18s %s\n", nm, paste(d, collapse = " | ")))
    }
  }
  ## The method version is the part a reader of a published number needs.
  ## If a table moved and its stamp did not, that is the error this whole
  ## mechanism exists to make visible, so it is named here as well as in
  ## the test.
  unbumped <- character(0L)
  for (nm in names(new)) {
    if (!is.data.frame(new[[nm]]) || is.null(old[[nm]])) next
    ov <- unique(old[[nm]]$method_version)
    nv <- unique(new[[nm]]$method_version)
    moved <- !isTRUE(all.equal(old[[nm]], new[[nm]]))
    if (moved && identical(ov, nv)) {
      unbumped <- c(unbumped, sprintf("%s (still %s)", nm, paste(nv, collapse = ",")))
    }
  }
  if (length(unbumped) && force.unbumped) {
    cat("\n  OVERRIDDEN, these changed under an unmoved stamp:\n")
    cat(paste0("    - ", unbumped, collapse = "\n"), "\n")
    cat("  Say in NEWS.md why none of these can move a cited number.\n")
    unbumped <- character(0L)
  }
  if (length(unbumped)) {
    ## This used to be a `cat()` and the write went ahead anyway, so a
    ## statistic could be changed and refrozen under its old stamp and the
    ## suite stayed green. The regression test then enforced the refreeze
    ## and not the bump, which is the opposite of what this file and
    ## test-regression.R both claimed. Refusing is the whole point: by
    ## this package's own rule a number computed under one form and one
    ## computed under another are not comparable, so a moved number under
    ## an unmoved stamp is the error, not a note.
    stop("These statistics changed but their method_version did not:\n",
         paste0("  - ", unbumped, collapse = "\n"),
         "\n\nBump each one in .METHOD_VERSIONS (R/utils-provenance.R), then",
         "\nrun this again. Nothing was written.",
         "\n\nIf the change genuinely cannot alter any cited number, say so",
         "\nexplicitly with IMMSTERNA_REFREEZE_UNBUMPED=yes, and say why in",
         "\nNEWS.md.",
         call. = FALSE)
  }
}

dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
saveRDS(new, out, version = 2L, compress = "xz")
cat(sprintf("\nWrote %s (%.0f KB)\n", out, file.size(out) / 1024))
cat("Frozen on:", new$platform[["platform"]], "/", new$platform[["blas"]], "\n")
