"""A common four-parameter box with at least four distinct primitive sinks."""

import json
import sys
from itertools import pairwise
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_separation"))
from words import b, certify, ctx, cycle, expand, mat, solve

# isort: split
from contrast import inside, proof_cell
from enclose import arcs_and_starts
from polish import equations
from robust import proof, setup
from width_arc import FlightChart

BETA = "14.31101908580433116096602669590494"
RADIUS = "3e-36"


def read(path):
    return json.loads((ROOT / "results" / path).read_text())


def nested():
    """Compare inward and outward bounds for the published classical windows."""
    small = read("chua-width/verified.json")["K38"]
    large = next(
        r for r in read("chua-doubled/intermediate.json") if r["id"] == "S08_CR"
    )
    lo, hi = b(small["lower"]["beta"]), b(small["upper"]["beta"])
    assert b(large["beta_lower"]) < lo < b(BETA, RADIUS) < hi < b(large["beta_upper"])
    # At this magnitude the binary64 grid has spacing 2**-49.
    i = 8056387527765055
    assert i < lo * 2**49 < hi * 2**49 < i + 1


def centers():
    # Keep the printed witness settings independent of the coexistence center.
    small = next(
        r
        for r in map(
            json.loads,
            (ROOT / "results/chua-peak-search/peaks.jsonl").read_text().splitlines(),
        )
        if r["K"] == 38
    )
    design = next(r for r in read("chua-design/index.json") if r["id"] == "K38")
    assert small["beta"] == design["beta"]
    assert small["yz"] == [design["y"], design["z"]]
    k = expand(small)
    assert k["states"][0][0] == design["x"]
    s = solve("CR", "S08")
    record = read("chua-doubled/partners.json")["S08_CR"]
    assert s["beta"] == record["beta"] and s["states"][0] == [record[i] for i in "xyz"]
    return s, k


def candidate(row, entry):
    root = {
        "beta": BETA,
        "times": row["t"],
        "starts_yz": [v[1:] for v in row["states"]],
    }
    if row["id"] == "S08_CR":
        # The marker is too far for the validator's tiny seed-correction budget.
        # Move the numerical proposal first. Recheck all flights independently.
        _, x = arcs_and_starts(entry, root)
        n = x.nrows()
        for _ in range(10):
            F, J, _ = equations(x.entries() + [b(BETA)], entry["code"], 1, 1)
            H = mat(n, n, [J[i, j].mid() for i in range(n) for j in range(n)])
            dx = H.solve(mat(n, 1, [F[i, 0].mid() for i in range(n)]))
            x = (x - dx).mid()
            if max(v.abs_upper() for v in dx.entries()) < b("1e-80"):
                break
        q = [v.str(115, radius=False) for v in x.entries()]
        root["times"] = q[2::3]
        root["starts_yz"] = [q[i : i + 2] for i in range(0, n, 3)]
    return root


def coords(arcs, beta):
    return [v for _, _, yz, _, _, t, _, _ in arcs for v in (*yz, t)] + [b(beta)]


def connect(row, arcs, counts):
    """Match both exact decimal sinks to a single arc of stable solutions."""
    full = row["regions"][::2]
    base = []
    _, cert = cycle(row, base)
    assert (cert["full_period_x_maxima"], cert["upward_returns"]) == counts
    start, target = coords(base, row["beta"]), coords(arcs, BETA)
    if row["id"] == "K38":
        with ctx.workdps(105):
            p, box, _, r, _, _, _, audit = proof_cell(
                [v.mid() for v in start], full, 1, b(0), b(1)
            )
            assert 14 < box[-1] < b("14.7")
            assert inside(target, p, r) and inside(start, p, r)
            assert (audit["peaks"], audit["returns"]) == counts
        return {"coordinate": "normalized trace", "cells": 1}

    with ctx.workdps(75):
        k, n = 23, 6
        chart = FlightChart(b(0), word=full, s=1, k=k)
        left = start[k].mid() - b("1e-8")
        right = target[k].mid() + b("1e-8")
        grid = [left + (right - left) * i / n for i in range(n + 1)]
        assert grid[0] < start[k] < grid[1] < grid[-2] < target[k] < grid[-1]
        previous = start
        for lo, hi in pairwise(grid):
            _, box, pair, mark, _, audit, _ = chart.cell(previous, lo, hi)
            assert mark is None and 14 < box[-1] < b("14.7")
            assert (audit["peaks"], audit["returns"]) == counts
            assert all(
                y.contains_interior(z) for y, z in zip(box, previous, strict=True)
            )
            previous = pair[1]
        assert all(y.contains_interior(z) for y, z in zip(box, target, strict=True))
    return {"coordinate": "eighth flight duration", "cells": n}


def family(row):
    assert row["inv"] == 1
    entry = {"code": row["regions"][::2], "symmetric": False}
    with ctx.workdps(190):
        arcs = []
        anchor = certify(
            entry, candidate(row, entry), qr="1e-52", br="1e-100", witness=arcs
        )
        assert anchor["status"] == "passed"
        counts = anchor["full_period_x_maxima"], anchor["upward_returns"]
        path = connect(row, arcs, counts)
        states = [
            [x, y.mid().str(105, radius=False), z.mid().str(105, radius=False)]
            for _, _, (y, z), x, _, _, _, _ in arcs
        ]
        times = [t.mid().str(105, radius=False) for _, _, _, _, _, t, _, _ in arcs]
        # The witness bounds for this exact decimal are used as the reference
        # solution in the robust proof. They must fit its uniqueness box.
        marker = {"beta": BETA, "peaks": counts[0], "returns": counts[1]}
        seed = setup(dict(row, beta=BETA, states=states, t=times))
        box = proof(seed, (marker, arcs), RADIUS, True)
        y, z = arcs[0][2]
        assert arcs[0][3] == 1
        return {
            "id": row["id"],
            "witness_beta": row["beta"],
            "connection": path,
            "peaks": counts[0],
            "returns": counts[1],
            "symmetric": False,
            "center_switch_xyz": ["1", y.str(42), z.str(42)],
            "center_period": b(anchor["full_period"]).str(42),
            "center_trace": b(anchor["trace_signed"]).str(20),
            "joint": box,
        }


def verify():
    with ctx.workdps(100):
        nested()
        pairs = [family(row) for row in centers()]
        assert [(v["peaks"], v["returns"]) for v in pairs] == [(5, 1), (38, 8)]
        assert b(pairs[0]["joint"]["period_range"]) < b(
            pairs[1]["joint"]["period_range"]
        )
        return {
            "center": {"alpha": "9", "beta": BETA, "m0": "-8/7", "m1": "-5/7"},
            "gamma": "0",
            "radius": RADIUS,
            "minimum_sinks": 4,
            "pairs": pairs,
        }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, allow_nan=False))
