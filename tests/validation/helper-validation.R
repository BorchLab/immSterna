## Full-replicate null simulations. Minutes, not seconds, so these are
## deliberately outside `make green`: `make validate` runs them, nightly in
## CI. `make test` runs reduced-replicate versions of the same simulations
## at correspondingly wider bands.
##
## The level of a test statistic is the acceptance criterion for this
## package, so it is re-verified on a schedule rather than only when
## somebody touches the file.
library(testthat)

## `test_dir()` runs with this directory as the working directory, so the
## package root is two levels up and the shared generators are one across.
## Works from a checkout as well as from an installed package, so that
## `make validate` does not need `make install` first.
## The CHECKOUT first, and the installed copy only as a fallback.
##
## It was the other way round, which meant that on any machine that had
## ever run `make install` these simulations re-verified the installed
## build and not the working tree. A stale install then gives a silent
## false green on the acceptance criterion this package is built around,
## and nothing in the output says which copy ran. So it says which.
.loaded <- if (requireNamespace("pkgload", quietly = TRUE) &&
               file.exists(file.path("..", "..", "DESCRIPTION"))) {
  pkgload::load_all(file.path("..", ".."), quiet = TRUE, export_all = FALSE)
  "the working tree"
} else {
  library(immSterna)
  paste("the installed package",
        as.character(utils::packageVersion("immSterna")))
}
cat(sprintf("\nvalidation suite loaded from %s\n", .loaded))

## The generators reach package internals: a basis spec, a conditional
## covariance and the softmax map are not exported and should not be.
## Under `library()` none of those is in scope, which is why the
## generators are sourced into an environment whose parent is the
## namespace rather than into this one. The functions they define keep
## that environment as their enclosure, so they resolve internals
## wherever they are called from, and copying the names across afterwards
## is what makes them visible to the test files.
##
## `.quiet` and `.hush` go in first, because the generators close over
## them.
.gen <- new.env(parent = asNamespace("immSterna"))
.gen$.quiet <- function(expr) suppressMessages(expr)
.gen$.hush <- function(expr) suppressWarnings(suppressMessages(expr))
for (.f in c("helper-nulls.R", "helper-intervals.R", "helper-regression.R")) {
  source(file.path("..", "testthat", .f), local = .gen)
}
for (.nm in ls(.gen, all.names = TRUE)) assign(.nm, get(.nm, envir = .gen))
rm(.f, .nm)
