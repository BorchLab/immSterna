## Convert the kneed fixture from JSON to the .rds the test suite reads.
## Human-run, deliberate, never part of `make green`. See
## inst/scripts/README.md.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
fx <- jsonlite::fromJSON(args[[1L]], simplifyVector = FALSE)
num <- function(z) as.numeric(unlist(z))
int1 <- function(z) if (is.null(z)) NA_integer_ else as.integer(z)

out <- list(
  meta = lapply(fx$meta, function(z) unlist(z)),
  cases = lapply(fx$cases, function(cs) list(
    label = cs$label,
    y = num(cs$y),
    knee = int1(cs$knee),
    cutoff = if (is.null(cs$cutoff)) NA_real_ else as.numeric(cs$cutoff),
    n.kept = int1(cs$n_kept)
  ))
)
path <- "tests/testthat/testdata/knee-fixture.rds"
saveRDS(out, path, version = 3L, compress = "xz")
cat(sprintf("wrote %s (%.0f KB), %d cases\n", path, file.size(path) / 1024,
            length(out$cases)))
