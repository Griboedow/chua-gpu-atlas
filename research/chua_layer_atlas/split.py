"""Reproduce the two separations of the E09 stable interval on the path to A."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve
from scipy.optimize import root

from window import (
    BASE,
    augmented,
    correct,
    local,
    marker,
    physical,
    step,
    unpack,
    window,
)

DIRECTION = np.array([0.015, 0.0015, 0.0])


def crossings(row, s, *, h=0.0005, length=0.18):
    """Continue through unstable segments and folds, starting towards smaller beta."""
    D, x = unpack(row)
    x = marker(D, x, np.array(BASE) + s * DIRECTION)
    t, marg, _ = local(D, x)
    t = -t
    for _ in range(round(length / h)):
        y = step(D, x, t, h)
        tn, new, _ = local(D, y)
        if t @ tn < 0:
            tn = -tn
        physical(D, y)
        for j in np.flatnonzero(marg * new < 0):
            M = [1, -1, 0][j]
            r = marg[j] / (marg[j] - new[j])
            sol = root(
                lambda z, M=M: augmented(D, z, M), x + (y - x) * r, jac=True, tol=1e-11
            )
            z = sol.x
            if max(abs(sol.fun)) > 1.0e-8:
                raise ValueError("inaccurate spectral root")
            if not (0 <= t @ (z - x) <= h):
                raise ValueError("outside bracket")
            physical(D, z)
            yield M, z
        x, t, marg = y, tn, new


def split_point(row, s, mark, a, b):
    """Find a double zero of the Schur margin along the solution curve F=0.

    Hold the projection on the chord fixed to compute the parameter partial
    derivative and vary the projection to compute the second derivative.
    """
    D, _ = unpack(row)
    sep = np.linalg.norm(a - b)
    u = (a - b) / sep
    e = np.eye(1, len(a), len(a) - 1).ravel()

    def f(z):
        x = z[:-1]
        D.params = np.array(BASE) + DIRECTION * z[-1]
        r, J = augmented(D, x, mark)
        dx = solve(np.vstack([J[:-1], u]), e)
        return np.r_[r, sep * (J[-1] @ dx)]

    result = root(f, np.r_[0.5 * (a + b), s], options={"xtol": 1.0e-11, "eps": 1e-14})
    error = max(abs(f(result.x)))
    if not result.success or error > 1e-7:
        raise ArithmeticError(result.message)
    x = result.x[:-1]
    sigma = result.x[-1]
    physical(D, x)

    def margin(ds, dh):
        D.params = np.array(BASE) + (sigma + ds) * DIRECTION
        y = step(D, x, u, dh) if dh else correct(D, x, lambda w: plane(D, w, x, u))
        return -mark * augmented(D, y, mark)[0][-1]

    h = 1e-5
    ds = (margin(h, 0) - margin(-h, 0)) / (2 * h)
    g = margin(0, 0)
    d2 = (margin(0, h) + margin(0, -h) - 2 * g) / h**2
    if not (ds < 0 and d2 > 0):
        raise ArithmeticError("not an opening gap")
    return {
        "mark": mark,
        "s": float(sigma),
        "beta": float(x[-1]),
        "residual": float(error),
        "parameter_slope": float(ds),
        "curvature": float(d2),
    }


def plane(D, x, origin, u):
    f, J = D.basic(x)
    return np.r_[f, u @ (x - origin)], np.vstack([J, u])


def regular_seed(D, x, beta):
    # Start at a +1 event and walk onto the stable side. Since
    # augmented uses T-1-D, its last row must decrease.
    e = np.eye(1, len(x), len(x) - 1).ravel()
    t = solve(augmented(D, x, 1)[1], -e)
    t /= np.linalg.norm(t)
    h = 0.00015
    for _ in range(250):
        y = step(D, x, t, h)
        if (x[-1] - beta) * (y[-1] - beta) <= 0:
            z = x + (y - x) * ((beta - x[-1]) / (y[-1] - x[-1]))
            # Only a starting guess for the independent interval routine.
            for _ in range(4):
                z[-1] = beta
                f, J = D.basic(z)
                z[:-1] -= solve(J[:, :-1], f)
            if min(local(D, z)[1]) <= 0:
                raise ValueError("unstable seed")
            return z
        x = y
        u = local(D, y)[0]
        t = u if t @ u > 0 else -u
    raise ValueError("coexistence seed not found")


def coexistence(row, events):
    """Enclose two distinct stable cycles for a single beta and one itinerary."""
    from validate import patch

    direction = ("0.01086", "0.001086", "0")
    beta = "14.4425596"
    D, _ = unpack(row)
    D.params = np.array(BASE) + np.array(direction, float)
    records = []
    hits = []
    for mark, x in events:
        if mark != 1:
            continue
        z = regular_seed(D, x, float(beta))
        seed = dict(
            row,
            beta=beta,
            t=z[2:-1:3].tolist(),
            states=np.c_[D.s, z[D.z], z[D.z + 1]].tolist(),
        )
        witness = []
        result = patch(seed, direction=direction, witness=witness)
        # Normalize by side. This identifies each outward hit and its inverse.
        y = [s * yz[0] for _, _, yz, s, *_ in witness[::2]]
        assert all(not a.overlaps(b) for i, a in enumerate(y) for b in y[i + 1 :])
        ranks = [1 + sum(b < a for b in y) for a in y]
        result.update(entry_y_ranks=ranks)
        records.append(result)
        hits.append(y)
    assert len(records) == 2
    for name in (
        "outer_word",
        "entry_y_ranks",
        "full_period_x_maxima",
        "upward_returns",
    ):
        assert records[0][name] == records[1][name], name
    # Every cyclic shift must map an outward hit to another outward hit.
    # Disjoint signed y enclosures therefore exclude every shift and inversion.
    gaps = [abs(a - b).abs_lower() for a in hits[0] for b in hits[1]]
    assert min(gaps) > 0
    assert min(gaps) > 3.32e-5
    return {
        "cycles": records,
        "min_signed_y_gap": str(min(gaps)),
        "comparisons": len(gaps),
        "status": "certified",
    }


def example(row, mesh=1):
    sections = {}
    pairs = []
    for s in [0.70, 0.724, 0.75, 1.0]:
        events = list(crossings(row, s, h=0.0005 / mesh))
        if s == 0.724:
            pair = coexistence(row, events)
        if s == 0.75:
            for (m, a), (n, b) in itertools.pairwise(events):
                if m == n:
                    pairs.append(split_point(row, s, m, a, b))
        obj = window(row, np.array(BASE) + s * DIRECTION, mesh=mesh)
        chain = [(obj["upper"]["mark"], obj["upper"]["beta"])]
        chain.extend((m, float(z[-1])) for m, z in events)
        if len(chain) % 2 or abs(chain[1][1] - obj["lower"]["beta"]) > 1e-9:
            raise ValueError("unexpected event chain")
        sections[str(s)] = {
            "marker": obj["beta"],
            "events": chain,
            "windows": [sorted([a[1], b[1]]) for a, b in zip(chain[::2], chain[1::2])],
        }
    return {
        "coexistence": pair,
        "continuation_status": "numerical",
        "splits": sorted(pairs, key=lambda e: e["s"]),
        "sections": sections,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("interval verification requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots", type=Path)
    parser.add_argument("--mesh", type=int, default=1)
    args = parser.parse_args()
    row = next(r for r in json.loads(args.roots.read_text()) if r["id"] == "E09")
    print(json.dumps(example(row, args.mesh), indent=2))
