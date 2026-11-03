## The published Pyro reference, and the one place its layout is decoded.
##
## PyTorch flattens a tensor row-major and R fills a matrix column-major,
## so every reshape below passes byrow = TRUE. Getting that wrong is
## silent: the objective still evaluates, it is just a different model.

.decomptcrFixture <- function() {
  readRDS(testthat::test_path("testdata", "decomptcr-fixture.rds"))
}

.pyroToDecomptcrPar <- function(flat, K, N, H = 32L) {
  g <- function(fmt, k) as.numeric(flat[[sprintf(fmt, k)]])
  ks <- seq_len(K) - 1L
  list(
    W1 = do.call(rbind, lapply(ks, function(k) g("AutoDelta.%d.layer_0.weight", k))),
    b1 = do.call(rbind, lapply(ks, function(k) g("AutoDelta.%d.layer_0.bias", k))),
    W2 = do.call(rbind, lapply(ks, function(k) {
      matrix(g("AutoDelta.%d.layer_1.weight", k), H, H, byrow = TRUE)
    })),
    b2 = do.call(rbind, lapply(ks, function(k) g("AutoDelta.%d.layer_1.bias", k))),
    W3 = do.call(rbind, lapply(ks, function(k) g("AutoDelta.%d.layer_2.weight", k))),
    b3 = matrix(vapply(ks, function(k) g("AutoDelta.%d.layer_2.bias", k), numeric(1L)),
                ncol = 1L),
    beta.raw = matrix(as.numeric(flat[["AutoDelta.beta"]]), N, K, byrow = TRUE),
    gene.scale = as.numeric(flat[["gene_scale"]]),
    std.raw = as.numeric(flat[["std"]])
  )
}

.decomptcrSetup <- function(fx = .decomptcrFixture()) {
  list(
    fx = fx,
    K = as.integer(fx$meta$K),
    N = as.integer(fx$meta$n_clone),
    dat = .decomptcrData(fx$times, fx$y),
    ctl = decomptcrControl(
      inverse.length.scale = fx$meta$inverse_length_scale,
      beta.prior = fx$meta$beta_prior
    )
  )
}
