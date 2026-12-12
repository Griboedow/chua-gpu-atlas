"""Five signed itineraries, every candidate from a specified discovery budget."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from flint import arb
from scipy.optimize import root

from card import describe
from fold import certify_fold
from forecast import predict
from precise import precise
from seeds import signed
from validate import normalized, patch
from window import BASE, augmented, correct, marker, unpack

# The first four tags refer to the examples from which the words were
# extracted. They do not impose a target peak count on other solutions.
WORDS = [
    (8, False, [1, -1, -1, -1, -1, -1, 2]),
    (14, False, [1, 1, 1, -1, -1, -2, -1, 1, 1, 3]),
    (12, False, [1, 2, 1, -3, -1, 2, 1, 2]),
    (13, True, [1, 3, 1, -2]),
    (5, False, [1, 1, 3]),
]
SHIFT = ["0.006", "-0.00035", "0.00027"]


def candidates(item):
    k, half, word = item
    budget = {"nb": 41, "ny": 121, "limit": 6} if k == 5 else {}
    rows = signed(word, half, **budget)
    for i, r in enumerate(rows, 1):
        r["id"] = f"word{k}_{i}"
    return rows


def turn(row):
    """Diagnose the observed loss of a graph over the displacement parameter."""
    D, x = unpack(row)
    d = np.array(SHIFT, float)
    a = 0.435
    center = marker(D, x, BASE + a * d)

    def system(w):
        D.params = BASE + w[-1] * d
        f, j = augmented(D, w[:-1], D.lam, True)
        return f, np.c_[j[:, :-3], j[:, -3:] @ d]

    def tangent(H):
        v = np.linalg.svd(H)[2][-1]
        return v if v[-2] >= 0 else -v

    def goal(w):
        f, H = system(w)
        return np.r_[f, tangent(H)[-1]]

    res = root(goal, np.r_[center, a], options={"xtol": 1.0e-11})
    if not res.success or max(abs(res.fun)) > 1.0e-6:
        raise ArithmeticError("unresolved turn")
    z = res.x
    _, H = system(z)
    v = tangent(H)
    h = 1e-5
    q = (system(z + h * v)[1] - system(z - h * v)[1]) @ v / (2 * h)
    curvature = np.linalg.solve(np.vstack([H, v]), np.r_[-q, 0])[-1]
    D.params = BASE + a * d
    other = correct(D, 2 * z[:-1] - center, lambda t: augmented(D, t, D.lam))
    # Certify the two markers on one side, independently of the fold estimate.
    betas = []
    for p in (center, other):
        u = dict(
            row,
            beta=p[-1],
            t=p[D.z + 2].tolist(),
            states=np.c_[D.s, p[D.z], p[D.z + 1]].tolist(),
        )
        m = normalized(u, ["0.00261", "-0.00015225", "0.00011745"])
        betas.append(m["beta"])
    assert arb(betas[0]) < arb(betas[1])
    return {
        "fold": certify_fold(row, z, SHIFT),
        "numerical_turn": z[-1],
        "numerical_beta": z[-2],
        "numerical_curvature": curvature,
        "nearby_fraction": a,
        "certified_betas": betas,
    }


def evaluate(r):
    card = describe(r, marked=True)
    out = {
        k: card[k]
        for k in ("id", "beta", "period", "section_returns", "peaks", "symmetric")
    }
    out.update(knot=card["members"][0]["knot"], polygon=card["polygon_sha256"])
    try:
        p = predict(r, SHIFT)
    except ValueError:
        out.update(status="unresolved target", diagnostic=turn(r))
        return out
    try:
        fixed = patch(p, SHIFT)
    except (AssertionError, ValueError, ArithmeticError) as err:
        out.update(
            initial_beta=p["beta"],
            initial_failure=str(err.args[0][0])
            if err.args and isinstance(err.args[0], tuple)
            else type(err).__name__,
        )
        p = precise(r, SHIFT)
        fixed = patch(p, SHIFT)
    m = normalized(p, SHIFT)
    end = describe(p, marked=True)
    assert end["members"][0]["knot"] == out["knot"]
    assert fixed["full_period_x_maxima"] == m["peaks"]
    out.update(
        status="verified",
        predicted_beta=p["beta"],
        order=p["order"],
        error_bound=arb(m["beta_error_upper"]).str(9),
        shift_beta=m["beta"],
        shift_period=m["period"],
        shift_peaks=m["peaks"],
        shift_returns=m["returns"],
        shift_polygon=end["polygon_sha256"],
    )
    return out


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("mode", choices=("seeds", "check"))
    a.add_argument("--input", type=Path)
    a.add_argument("--jobs", type=int, default=1)
    args = a.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        if args.mode == "seeds":
            data = [r for group in pool.map(candidates, WORDS) for r in group]
        else:
            if not args.input:
                a.error("supply the generated seeds")
            data = list(pool.map(evaluate, json.loads(args.input.read_text())))
    print(json.dumps(data, indent=2, allow_nan=False))
