<p align="right">
  <img src="man/figures/logo.png" height="139" alt="immSterna hex sticker" />
</p>

# immSterna

Shared continuous-time basis decomposition of TCR and BCR clonal trajectories.

An R port and principled rebuild of DecompTCR (Shi, Nazaret and Azizi,
*Nature Immunology*, 2026), built for the scRepertoire and immApex
ecosystem.

<!-- badges: start -->
<!-- badges: end -->

## The model

Each clone's frequency trajectory is a weighted sum of a small library of
smooth curves that every clone shares:

$$\mu_i(t) = s_i \sum_{k=1}^{K} \beta_{ik}\, b_k(t)$$

The basis $b_k$ is shared across the cohort, $\beta_i$ lies on the simplex
and carries the clone's *shape*, and $s_i$ carries its *size*. Time is
continuous, so irregular visits are read where they fall rather than binned
onto a grid that does not exist.

Counts enter a negative binomial likelihood with each sample's sequencing depth
as a log offset. A clone missing from a shallow sample therefore costs almost
nothing, while the same absence from a deep one is strong evidence. For a clone
at frequency 2e-4 with dispersion 20, an observed zero costs 27.7 log
likelihood in a 300,000-template sample and 0.59 in a 3,000-template one. That
falls out of the likelihood rather than being bolted on, and there is no floor
to tune.

## Two engines, one interface

```r
runSterna(tr, engine = c("sterna", "decomptcr"), ...)
```

`engine = "decomptcr"` reproduces the published code path. Its objective
and gradient match the original Pyro implementation to machine precision at
fixed parameter values, pinned by a committed fixture.

`engine = "sterna"` is the rebuild. It replaces the Gaussian likelihood on
rescaled frequency with a count likelihood that carries depth, the 1→32→32→1
neural basis with an identifiable penalized spline basis, and clone-level
p-values with a test that holds its nominal level when clones are nested in
subjects.

## Installation

```r
remotes::install_github("BorchLab/immSterna")
```

Requires R 4.5 or later.

## Quick start

```r
library(immSterna)

tr <- simulateTrajectories(
  n.group = 6,
  n.clone = 25,
  K = 3,
  times = c(0, 30, 90, 180, 365),
  condition = rep(c("stable", "rejecting"), each = 3),
  condition.effect = c(1.2, 0, 0),
  seed = 1
)

selectK(tr, n.basis = 1:4, lambda = 0.1, seed = 1, nest.by = ".block")

fit <- runSterna(tr, n.basis = 3, lambda = 0.1, seed = 1)

plotBasis(fit)
plotTrajectory(fit, top = 6)
plotCloneFlow(fit, top = 30)

testEnrichment(fit,
               condition = "condition",
               nest.by = ".block",
               seed = 1,
               n.perm = 999)
```

A real cohort arrives through `combineTrajectories()`, which takes a
scRepertoire list, a Seurat or SingleCellExperiment object, or a bulk long
table. Nothing is inferred. Every column is read because the caller named
it, and a missing one is an error rather than a guess.

For BCR, `callLineages()` builds trajectories on clonal lineages rather
than exact sequences, because somatic hypermutation fragments one lineage
into many exact-sequence "clones". On a simulated repertoire, lineage
calling recovers the truth at an adjusted Rand index of 1.000 where exact
matching reaches 0.065 and turns 325 real lineages into 568 apparent
clones.

## Choosing a component count

`selectK()` scores each candidate by how well it predicts the clones of groups
it never saw, with each clone's weights and amplitude integrated out, and
accepts a candidate when it improves on the one below it over those groups.
`basisStability()` answers the other question: whether the components a chosen
`K` gives back are the same ones on a refit.

The score is evaluated by quadrature and not by the Laplace approximation the
engine fits with, because the Laplace approximation cannot compare one `K`
against another.

## Three key considerations

**`seed` and `lambda` have no defaults.** A factorization of this kind is
permutation-invariant and only weakly identified. An unseeded fit is not
reproducible and is not a result, and a basis fitted at one smoothing weight is
a different estimate from one fitted at another.

**`nest.by` is required for enrichment, and the reason is measured.** On 54
subjects of 200 clones each under a pure null with group labels assigned at
random, a clone-level Mann-Whitney test rejects at **0.873** against a nominal
0.05. Subject-level permutation holds at 0.047. The clone-level test is still
available behind an explicit argument, and asking for it prints that number.

**The basis is identified only up to its convex hull.** Two bases at correlation
0.995 can give every clone's mean at every time agreeing to 2.2e-16, so mean
trajectories and amplitudes recover well while individual components do not.
Read trajectories with confidence and components with care.

## Known limitation

A fit with `n.basis` above 1 can report `fit@convergence$status` of 1 with a
very large gradient. When it does, the cause is usually one clone rather than
the cohort or the optimizer, and the package now says which clone.

The inner Hessian is block diagonal, one block per clone, so the Laplace term
is a sum of log determinants over clones and exists only if every block is
positive definite. A single low-abundance clone with a flat profile can have
weights its own observations cannot identify, and one such block makes the
marginal objective undefined for everyone.

## Documentation

```r
vignette("immSterna")
```

## The method this ports

Shi, Nazaret and Azizi, *Nature Immunology* (2026),
[doi:10.1038/s41590-026-02631-2](https://doi.org/10.1038/s41590-026-02631-2).

