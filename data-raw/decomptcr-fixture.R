## Convert the Pyro fixture from JSON to the .rds the test suite reads.
## Human-run, deliberate, never part of `make green`. See
## inst/scripts/README.md.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
fx <- jsonlite::fromJSON(args[[1L]], simplifyVector = FALSE)

num <- function(z) as.numeric(unlist(z))
N <- fx$meta$n_clone
Tn <- fx$meta$n_time

y <- num(fx$data_flat)
y[unlist(fx$data_na)] <- NA_real_
y <- matrix(y, N, Tn, byrow = TRUE)

out <- list(
  meta = lapply(fx$meta, function(z) if (length(z) == 1L) unlist(z) else z),
  times = num(fx$times),
  y = y,
  param_names = unlist(fx$param_names),
  param_shapes = lapply(fx$param_shapes, function(z) as.integer(unlist(z))),
  optimizer = list(
    lr = as.numeric(fx$optimizer$lr),
    weight.decay = as.numeric(fx$optimizer$weight_decay),
    clip.value = as.numeric(fx$optimizer$clip_value),
    lrd = as.numeric(fx$optimizer$lrd),
    n.iter.for.lrd = as.integer(fx$optimizer$n_iter_for_lrd),
    betas = num(fx$optimizer$betas),
    eps = as.numeric(fx$optimizer$eps),
    n.steps = as.integer(fx$optimizer$n_steps),
    losses = num(fx$optimizer$losses),
    ## One row per state, starting before the first step.
    peaks = do.call(rbind, lapply(fx$optimizer$peaks, function(z) as.integer(unlist(z)))),
    params.after = lapply(fx$optimizer$params_after, function(sn) lapply(sn, num))
  ),
  points = lapply(fx$points, function(pt) list(
    label = pt$label,
    loss = as.numeric(pt$loss),
    loss.float32 = as.numeric(pt$loss_float32),
    params = lapply(pt$params, num),
    grads = lapply(pt$grads, num)
  ))
)

path <- "tests/testthat/testdata/decomptcr-fixture.rds"
saveRDS(out, path, version = 3L, compress = "xz")
cat(sprintf("wrote %s (%.0f KB)\n", path, file.size(path) / 1024))
