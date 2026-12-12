"""Join the two neutral E09 onsets to a common family of primitive sinks."""

import json
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_layer_atlas"))
from width_arc import FlightChart, coordinate_box, identity, maxabs, seed, vector
from width_connect import lift
from width_onset import jets, onset

if not __debug__:
    raise RuntimeError("Enable assertions for the interval proofs")


def last_cell(z, mark, left, start, end):
    """Prove existence on the closed terminal segment and uniqueness of its neutral point."""
    a, T = [x.union(y) for x, y in zip(start, end)]
    dT = (end[1] - start[1]) / (end[0] - start[0])
    chart = FlightChart(a)
    n = chart.n
    p = [v.mid() for v in z[:-1]]
    F, J, _ = chart.modal(p, T)
    C = J.mid().inv().mid()
    r = (maxabs(C * F) * 4).upper()
    X = coordinate_box(p, [r] * (n + 1))
    _, H, _ = chart.modal(X, T)
    delta = vector([b(0, r)] * (n + 1))
    ratio = maxabs(C * F + (chart.I - C * H) * delta) / r
    assert ratio < 1
    assert all(
        v.contains_interior(w) and v.contains_interior(u)
        for v, w, u in zip(X, z[:-1], left, strict=True)
    )
    cnt = chart.audit(X)
    assert (cnt["peaks"], cnt["returns"]) == (11, 3)
    # The extra row fixes the straight line T(a). Its zeros with the
    # matching equations and M_m=0 include the already enclosed onset.
    f, L, _, D = jets(chart, X, [b(0)] * (n + 2), mark)
    assert 2 * (1 + D) - f[n, 0] > 0
    W = mat(n + 2, n + 2)
    for i in range(n + 1):
        for j in range(n + 2):
            W[i, j] = L[i, j]
    W[n + 1, chart.k] = 1
    W[n + 1, n + 1] = -dT
    Q = identity(n + 2) - W.mid().inv().mid() * W
    rho = maxabs(Q * vector([b(0, 1)] * (n + 2)))
    assert rho < 1, (rho, r)
    return {"graph_bound": ratio.upper().str(7), "neutral_bound": rho.upper().str(7)}


def path(m, a_guess, t_guess, initial):
    z = []
    event = onset(m, a_guess, t_guess, witness=z)
    # Reproduce the exact same anchor enclosure as width_arc.anchors.
    with ctx.workdps(65):
        start = (b("0.70"), b(initial))
        x = seed(start)
    end = (z[-1], z[17])

    def at(s):
        return tuple(v + s * (w - v) for v, w in zip(start, end))

    ratios = []
    for i in range(160):
        s, t = (1 - (b(5) / 6) ** j for j in [i, i + 1])
        x, eta = lift(x, at(s), at(t), False)
        ratios.append(eta)
    terminal = last_cell(z, m, x, at(t), end)
    return {
        "mark": m,
        "start": [".70", initial],
        "end": [event["a"], event["T"]],
        "cells": len(ratios),
        "max_bound": max(ratios).upper().str(7),
        "terminal": terminal,
    }


if __name__ == "__main__":
    ctx.dps = 90
    print(
        json.dumps(
            [path(1, ".72136", "3.062", "3.060"), path(-1, ".72677", "3.02", "3.020")],
            indent=2,
        )
    )
