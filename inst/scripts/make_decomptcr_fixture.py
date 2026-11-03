"""Export (parameter vector, joint log-density, gradient) triples from the
DecompTCR model, for the R port to be checked against.

The guide is AutoDelta, so the Trace_ELBO loss is exactly -log p(data, z)
at the point: the Delta guide contributes zero and no log-abs-det-Jacobian
is added. Verified here rather than assumed.

Pyro's parameter store transforms a constrained site with `transform_to`,
not `biject_to`, so the simplex site `beta` is stored as K unconstrained
reals per clone and mapped by SOFTMAX, not by stick-breaking. The R port
has to use the same map or the gradients cannot agree.

Usage: python export_fixture.py <out.json>
"""
import json
import os
import sys

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pyro
import pyro.poutine
from pyro.infer import Trace_ELBO
from pyro.infer.autoguide import AutoDelta
from torch.distributions import constraints, transform_to

from decomptcr_reference import BasisDecomposition

K, N, T = 3, 5, 7
ELL = 5.0            # inverse_length_scale, the applied-analysis value
BETA_PRIOR = 1.1     # the applied-analysis value
INIT_SEED = 11

assert type(transform_to(constraints.simplex)).__name__ == "SoftmaxTransform", \
    "the simplex transform changed; the port's beta parameterization depends on it"


def make_data():
    """Deterministic toy data carrying all three observation states."""
    rng = np.random.default_rng(0)
    d = rng.random((N, T)) * 0.8 + 0.1
    d[0, 2] = np.nan     # not sampled
    d[1, 5] = np.nan
    d[3, 0] = np.nan
    d[3, 6] = np.nan
    d[2, 4] = 0.0        # measured zero, which is an ordinary observation here
    return d


def build(dtype):
    torch.set_default_dtype(dtype)
    pyro.set_rng_seed(INIT_SEED)
    pyro.clear_param_store()
    times = torch.tensor(np.linspace(-1.0, 1.0, T), dtype=dtype)
    data = torch.tensor(make_data(), dtype=dtype)
    model = BasisDecomposition(K, n_clones=N, batch_size=None,
                               beta_prior=BETA_PRIOR,
                               inverse_length_scale=ELL, normalized_mode=True)
    guide = AutoDelta(model)
    Trace_ELBO().differentiable_loss(model, guide, times, data)   # creates params
    return model, guide, times, data


def param_names(ps):
    nn = [f"{k}.layer_{i}.{w}" for k in range(K) for i in range(3)
          for w in ("weight", "bias")]
    return [f"AutoDelta.{n}" for n in nn] + ["AutoDelta.beta", "gene_scale", "std"]


def evaluate(model, guide, times, data, names, values=None):
    ps = pyro.get_param_store()
    if values is not None:
        with torch.no_grad():
            for n in names:
                ps._params[n].copy_(torch.tensor(values[n],
                                                 dtype=ps._params[n].dtype)
                                    .reshape(ps._params[n].shape))
    for n in names:
        ps._params[n].grad = None
    loss = Trace_ELBO().differentiable_loss(model, guide, times, data)
    grads = torch.autograd.grad(loss, [ps._params[n] for n in names])
    return float(loss), {n: g.detach().double().reshape(-1).tolist()
                         for n, g in zip(names, grads)}


def current(ps, names):
    return {n: ps._params[n].detach().double().reshape(-1).tolist() for n in names}


def peaks(model, guide, times, data):
    """Which evaluated time each component peaks at, 1-based for R.

    The basis has to be evaluated under the guide's current values. Calling
    model.get_basis() on its own looks right and is not: every weight in it
    is a PyroSample, so outside a trace each call draws a fresh set from the
    prior and the answer is random. Replaying the guide's trace substitutes
    the AutoDelta point estimates instead.
    """
    guide_trace = pyro.poutine.trace(guide).get_trace(times, data)
    with torch.no_grad():
        with pyro.poutine.replay(trace=guide_trace):
            b = model.get_basis(times)
    return [int(torch.argmax(b[:, k])) + 1 for k in range(b.shape[1])]


def optimizer_trace(model, guide, times, data, names, start, n_steps, n_iter):
    """Run ClippedAdam from a fixed starting point and record where it goes.

    The published code cannot be reproduced end to end: AutoDelta initializes
    from `init_to_median`, which draws from the prior, so two RNG streams give
    two different fits. Starting both optimizers from the SAME point removes
    that, and what is left is the optimizer itself: the learning-rate decay,
    the element-wise clamp, the L2 weight decay, and Adam's moments.
    """
    import pyro.optim

    ps = pyro.get_param_store()
    with torch.no_grad():
        for n in names:
            ps._params[n].copy_(torch.tensor(start[n], dtype=ps._params[n].dtype)
                                .reshape(ps._params[n].shape))

    lrd = 0.1 ** (1.0 / n_iter)
    opt = pyro.optim.ClippedAdam({"lr": 1e-2, "weight_decay": 1e-7,
                                  "clip_norm": 10.0, "lrd": lrd})
    svi = pyro.infer.SVI(model, guide, opt, loss=Trace_ELBO())

    losses, peak_trace, snapshots = [], [peaks(model, guide, times, data)], {}
    for step in range(1, n_steps + 1):
        losses.append(float(svi.step(times, data)))
        peak_trace.append(peaks(model, guide, times, data))
        if step in (1, n_steps):
            snapshots[str(step)] = current(ps, names)
    return {"lr": 1e-2, "weight_decay": 1e-7, "clip_value": 10.0,
            "lrd": lrd, "n_iter_for_lrd": n_iter, "betas": [0.9, 0.999],
            "eps": 1e-8, "n_steps": n_steps, "losses": losses,
            "peaks": peak_trace, "params_after": snapshots}


def main(out_path):
    model, guide, times, data = build(torch.float64)
    ps = pyro.get_param_store()
    names = param_names(ps)
    assert sorted(names) == sorted(ps._params), (set(names) ^ set(ps._params))
    shapes = {n: list(ps._params[n].shape) for n in names}

    # Point 1: Pyro's own seeded initialization.
    p1 = current(ps, names)
    loss1, g1 = evaluate(model, guide, times, data, names)

    # Point 2: a deterministic perturbation, so the fixture is not only
    # testing the neighbourhood of one special point.
    rng = np.random.default_rng(7)
    p2 = {n: (np.asarray(p1[n]) + rng.normal(0.0, 0.3, len(p1[n]))).tolist()
          for n in names}
    loss2, g2 = evaluate(model, guide, times, data, names, p2)

    # Optimizer trace, from point 1, with the published settings. Before the
    # float32 rebuild, because build() flips the default dtype and clears the
    # parameter store, which would leave this model and guide stale.
    trace = optimizer_trace(model, guide, times, data, names, p1,
                            n_steps=10, n_iter=100)

    # The same two points in float32, which is what the published path ran.
    # Losses only: the point is to record the precision, not to re-test the
    # mathematics.
    m32, gd32, t32, d32 = build(torch.float32)
    ps32 = pyro.get_param_store()
    loss1_32, _ = evaluate(m32, gd32, t32, d32, names, p1)
    loss2_32, _ = evaluate(m32, gd32, t32, d32, names, p2)

    d = make_data()
    fixture = {
        "meta": {
            "source": "azizilab/GVHD_Reproducibility DecompTCR model_batch.py",
            "torch": torch.__version__, "pyro": pyro.__version__,
            "K": K, "n_clone": N, "n_time": T,
            "inverse_length_scale": ELL, "beta_prior": BETA_PRIOR,
            "init_seed": INIT_SEED,
            "guide": "AutoDelta", "elbo": "Trace_ELBO",
            "simplex_transform": "SoftmaxTransform",
            "jacobian_in_objective": False,
        },
        "times": np.linspace(-1.0, 1.0, T).tolist(),
        # Flat row-major, with the mask separate, so that no JSON reader
        # has to guess what a null inside a nested array meant.
        "data_flat": [0.0 if np.isnan(v) else float(v) for v in d.reshape(-1)],
        "data_na": [bool(np.isnan(v)) for v in d.reshape(-1)],
        "data_dim": [N, T],
        "param_names": names,
        "param_shapes": shapes,
        "points": [
            {"label": "pyro_init", "params": p1, "loss": loss1, "grads": g1,
             "loss_float32": loss1_32},
            {"label": "perturbed", "params": p2, "loss": loss2, "grads": g2,
             "loss_float32": loss2_32},
        ],
        "optimizer": trace,
    }
    with open(out_path, "w") as fh:
        json.dump(fixture, fh)
    n = sum(len(v) for v in p1.values())
    print(f"wrote {out_path}")
    print(f"  {len(names)} tensors, {n} unconstrained scalars")
    print(f"  point 1 loss {loss1:.10f}  (float32 {loss1_32:.6f})")
    print(f"  point 2 loss {loss2:.10f}  (float32 {loss2_32:.6f})")
    print(f"  optimizer: {trace['n_steps']} steps, "
          f"loss {trace['losses'][0]:.6f} -> {trace['losses'][-1]:.6f}")
    print(f"  peaks {trace['peaks'][0]} -> {trace['peaks'][-1]}")
    print(f"  size {os.path.getsize(out_path)/1e6:.2f} MB")


if __name__ == "__main__":
    main(sys.argv[1])
