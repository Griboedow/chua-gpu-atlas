"""Lift paths joining E09 stable windows through parameter space."""

import itertools
import json
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from isotopy import certify_polygon
from validate import identity, normalized
from width_arc import (
    ROUTES,
    FlightChart,
    coordinate_box,
    radii,
    seed,
    upper,
)


def lift(x, l, r, last):
    a, T = ((x + y) / 2 for x, y in zip(l, r))
    da, dt = ((y - x) / 2 for x, y in zip(l, r))
    ch = FlightChart(a)
    A = FlightChart(a + b(0, abs(da)))
    p, F, _J, C = ch.refine(x, T)
    _, _, U = ch.modal(p, T, parameter=True)
    c = (C * (ch.unit * dt - U * da)).mid()
    r0 = [(abs(t) + b("1e-36")).upper() for t in c.entries()]
    for _ in range(10):
        X = coordinate_box(p, r0)
        _, H, Q = A.modal(X, T, parameter=True)
        E = ch.I - C * H
        rhs = (C * F + C * (H * c + Q * da - ch.unit * dt) * b(0, 1)).entries()
        radius, eta = radii(E, rhs)
        test = [(abs(t) + d).upper() for t, d in zip(c.entries(), radius)]
        if all(v < w for v, w in zip(test, r0)):
            break
        r0 = [(max(v, w) * b("1.1")).upper() for v, w in zip(test, r0)]
    else:
        raise ArithmeticError("lift tube")
    n = ch.n
    for m in (-1, 1):
        _, W, _ = A.modal(X, T, mark=m)
        block = mat(n, n, [W[i, j] for i in range(n) for j in range(n)])
        defect = identity(n) - block.mid().inv().mid() * block
        radii(defect, [b(1)] * n)
    cnt = A.audit(X)
    assert (cnt["peaks"], cnt["returns"]) == (11, 3)
    y = FlightChart(r[0]).enclose(p, T=r[1])
    assert all(v.contains_interior(w) for v, w in zip(X, y))
    assert all(v.contains_interior(w) for v, w in zip(X, x))
    if last:
        assert all(v.contains_interior(w) for v, w in zip(X, seed(r)))
    return y, eta


def segment(l, r):
    start, end = tuple(map(b, l)), tuple(map(b, r))
    x = seed(start)
    ratios = []

    def walk(x, p, q, depth, last):
        try:
            y, eta = lift(x, p, q, last)
            ratios.append(eta)
            return y
        except (ValueError, AssertionError, ZeroDivisionError, ArithmeticError):
            if depth >= 15:
                print(l, r, p, q, flush=True)
                raise
            mid = tuple((a + b) / 2 for a, b in zip(p, q))
            z = walk(x, p, mid, depth + 1, False)
            return walk(z, mid, q, depth + 1, last)

    y = walk(x, start, end, 0, True)
    return {
        "start": l,
        "end": r,
        "cells": len(ratios),
        "ratio": upper(max(ratios)),
        "beta_start": x[-1].str(21),
        "beta_end": y[-1].str(21),
    }


def reference():
    """Connect the a=0 start to the exact E09 half-return multiplier marker."""
    with ctx.workdps(65):
        ch = FlightChart(b(0))
        start = seed((b(0), b("3.03546")))
        x, X, _pair, events, _rho, _cnt, _ = ch.cell(start, b("3.03545"), b("3.03547"))
        assert not events
        assert all(y.contains_interior(z) for y, z in zip(X, start))
        u = ch.enclose(x, m=b(".5"))
        row = {
            "id": "E09",
            "inv": ch.s,
            "regions": [r for s in ch.word for r in (s, 0)],
            "states": [
                [ch.word[i // 2], u[3 * i].mid().str(43), u[3 * i + 1].mid().str(43)]
                for i in range(ch.n // 3)
            ],
            "beta": u[-1].mid().str(43),
            "t": [z.mid().str(43) for z in u[2:-1:3]],
        }
        witness = []
        marker = normalized(row, witness=witness)
        root = [
            v for A, c, yz, _start, _stop, t, side, flip in witness for v in (*yz, t)
        ]
        root.append(-witness[0][0][2, 1])
        assert all(y.contains_interior(z) for y, z in zip(X, root))
        assert b("3.03545") < root[ch.k] < b("3.03547")
        fn = (
            Path(__file__).resolve().parents[2]
            / "results/chua-layer-forecast/isotopy_normalized.json"
        )
        archive = next(r for r in json.loads(fn.read_text()) if r["id"] == "E09")
        _, pq = certify_polygon(row, samples=archive["samples"], witness=witness)
        assert pq["sha256"] == archive["sha256"] and marker["beta"] == archive["beta"]
        return {
            "id": row["id"],
            "marker": marker["beta"],
            "T": root[ch.k].str(21),
            "polygon": pq["sha256"],
        }


def verify(path):
    ctx.dps = 65
    return [segment(l, r) for l, r in itertools.pairwise(path)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(3) as pool:
        print(
            json.dumps(
                {"reference": reference(), "paths": list(pool.map(verify, ROUTES))},
                indent=2,
            )
        )
