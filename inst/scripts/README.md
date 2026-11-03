# Dev-time scripts

Not used at run time and not needed to install the package.

## The DecompTCR reference fixture

`make_decomptcr_fixture.py` exports, from the published Pyro model,
`(parameter vector, joint log-density, gradient)` triples at fixed points.
`tests/testthat/test-decomptcr-fixture.R` asserts the R port reproduces
them.

Final fits cannot be compared: Adam from two different RNG streams lands
in different local optima, and the published notebook's fitting cell is
commented out in favor of a saved checkpoint, so the published figure
cannot be regenerated from the upstream repository at all. The pointwise
objective and its gradient are the right invariant, and they are exact.

`decomptcr_reference.py` is a hand transcription of
`DecompTCR/decompTCR/tools/_basis_decomposition/model_batch.py` from
`azizilab/GVHD_Reproducibility`, classes `RealFunction` and
`BasisDecomposition` (the `normalized_mode=True` branch) plus
`get_basis()`. It is transcribed rather than imported so that regenerating
the fixture executes no downloaded code, and it is committed here so that
the transcription can be reviewed against the original rather than taken
on trust.

To regenerate:

```
uv venv pyroenv --python 3.12
VIRTUAL_ENV=pyroenv uv pip install "torch==2.6.0" "pyro-ppl==1.9.1" "numpy==1.26.4"
pyroenv/bin/python -I inst/scripts/make_decomptcr_fixture.py fixture.json
Rscript data-raw/decomptcr-fixture.R fixture.json
```

## The elbow-finder reference fixture

`make_knee_fixture.py` exports `kneed` 0.8.5's answers on thirteen curves.
The published assignment step uses that elbow finder to decide, per
component, which clones belong to it, and it is the one piece of the
analysis the Methods do not describe at all, so every "n clones in basis
k" the paper reports depends on reproducing it.

```
pyroenv/bin/python -I inst/scripts/make_knee_fixture.py knee.json
Rscript data-raw/knee-fixture.R knee.json
```

The R port agrees exactly on all eleven curves with real shape and
deliberately refuses the two degenerate ones, where `kneed` returns an
index decided by floating-point noise. `R/kneeLocator.R` documents the
measurements.

Python is a development dependency only. It is never a run-time or build
dependency of the package.
