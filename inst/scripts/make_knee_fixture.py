"""Export KneeLocator results for the R port to be checked against.

The published assignment step picks, for each basis, the elbow of that
basis's sorted weight curve and keeps the clones above it. It is the one
piece of the analysis the Methods do not describe at all, and it is what
decides every "n clones in basis k" the paper reports, so it has to be
reproduced exactly rather than approximated.

Settings are the published ones: curve="convex", direction="decreasing",
interp_method="polynomial", polynomial_degree=4, S=10.

Usage: python make_knee_fixture.py <out.json>
"""
import json
import os
import sys

import numpy as np
from kneed import KneeLocator

S = 10.0
DEGREE = 4


def cases():
    """Sorted-descending weight curves of the shape the real ones have."""
    rng = np.random.default_rng(0)
    out = []
    for n in (50, 200, 1000):
        for conc in (0.1, 1.1, 5.0):
            w = rng.dirichlet(np.repeat(conc, 8), size=n)[:, 0]
            out.append((f"dirichlet_n{n}_conc{conc}", np.sort(w)[::-1].copy()))
    # Shapes that are not a decaying weight curve, to pin the edge cases.
    out.append(("linear_n100", np.linspace(1.0, 0.0, 100)))
    out.append(("constant_n100", np.repeat(0.25, 100)))
    out.append(("step_n120", np.r_[np.repeat(0.9, 20), np.repeat(0.01, 100)]))
    out.append(("exp_n300", np.exp(-np.linspace(0, 8, 300))))
    return out


def main(out_path):
    recs = []
    for label, y in cases():
        x = np.arange(len(y))
        try:
            kn = KneeLocator(x, y, curve="convex", direction="decreasing",
                             S=S, interp_method="polynomial",
                             polynomial_degree=DEGREE)
            knee = kn.knee
        except Exception as exc:                      # noqa: BLE001
            recs.append({"label": label, "y": y.tolist(), "knee": None,
                         "cutoff": None, "error": type(exc).__name__})
            continue
        recs.append({
            "label": label,
            "y": y.tolist(),
            # 1-based for R; null when kneed finds no knee at all.
            "knee": None if knee is None else int(knee) + 1,
            "cutoff": None if knee is None else float(y[knee]),
            "n_kept": None if knee is None else int((y > y[knee]).sum()),
            "error": None,
        })
    import kneed
    fixture = {"meta": {"kneed": kneed.__version__, "S": S,
                        "curve": "convex", "direction": "decreasing",
                        "interp_method": "polynomial",
                        "polynomial_degree": DEGREE},
               "cases": recs}
    with open(out_path, "w") as fh:
        json.dump(fixture, fh)
    print(f"wrote {out_path} ({os.path.getsize(out_path)/1e3:.0f} KB)")
    for r in recs:
        print(f"  {r['label']:24s} n={len(r['y']):5d} knee={r['knee']} "
              f"cutoff={r['cutoff']} kept={r['n_kept']} {r['error'] or ''}")


if __name__ == "__main__":
    main(sys.argv[1])
