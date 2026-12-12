"""Recognize the long markers inside the saddle and excursion charts."""

import json
import sys
from pathlib import Path

from basin import field
from flint import arb as b
from flint import arb_mat as mat
from verify_torus import ROOT, key, marker, physical

sys.path.insert(0, str(ROOT))
for folder in ("chua_torus_saddle", "chua_torus_width"):
    sys.path.insert(0, str(ROOT / "research" / folder))
from research.chua_flights.certify_chua_saddle import enclose_saddle
from torus_saddle import BASE, EXCURSION, col, saddle_center, setup


def up(X, j):
    """Enclose the unique upward crossing before signed half-step 2j."""
    n = len(X) - 1
    k = (24 * j - 3) % n
    y, z, t = X[k : k + 3]
    A, _ = field(0, X[-1])
    start = mat([[-1], [y], [z]])
    time = b(".4").mid()
    for _ in range(7):
        x = (A * time).exp() * start
        time = (time - x[0, 0] / (A * x)[0, 0]).mid()
    l = time - b("1e-42")
    u = time + b("1e-42")
    assert 0 < l < u < t
    assert ((A * l).exp() * start)[0, 0] < 0 < ((A * u).exp() * start)[0, 0]
    x = (A * l.union(u)).exp() * start
    assert x[1, 0] > 0
    return col([x[1, 0], x[2, 0]])


def positions(row, record):
    N = record["N"]
    X = marker(row)
    f, V, a0, beta0 = setup(110)
    assert record["x"] == 1
    assert abs(X[0] - b(record["y"])) < b("1e-47")
    assert abs(X[1] - b(record["z"])) < b("1e-47")
    assert abs(sum(X[2:-1:3]) - b(record["period"])) < b("1e-47")
    assert physical(row, X)["returns"] == N
    W = V.inv()
    beta = X[-1]
    assert abs(beta - beta0) < b("5e-14")
    p, *_ = enclose_saddle(f, saddle_center(f, beta), beta, "1e-78")
    cert = json.loads((BASE / "certificate.json").read_text())
    bounds = cert["parameter_family_saddle"]["krawczyk"]["box"]
    for x, v in zip(p.entries(), bounds, strict=True):
        assert b(v["lower"]) < x < b(v["upper"])
    return [list((W * (up(X, j - 19) - p)).entries()) for j in range(N)], a0


def check(item):
    folder, record = item
    N = record["N"]
    row = json.loads((folder / (key(N) + ".json")).read_text())
    assert record["id"] == row["id"] and row["beta"] == record["beta"]
    P, a0 = positions(row, record)
    X, v = P[0]
    Y = P[EXCURSION][1]
    turns = P[EXCURSION:] + P[:1]
    assert len(turns) == N - EXCURSION + 1
    assert abs(X - a0) < b("1.8e-17") and abs(v) < b("1.4e-13")
    assert abs(X) < b("5.147e-8") and abs(Y) < b("1.1e-11")
    assert all(abs(u) < b("5.6e-8") and abs(s) < b("7e-11") for u, s in turns)
    from bounds import enclosures

    _, location, width = enclosures(N)
    assert location.contains_interior(b(record["beta_lower"]))
    assert location.contains_interior(b(record["beta_upper"]))
    assert width.contains_interior(b(record["width"]))
    return {"N": N, "X_minus_a0": (X - a0).str(12), "v": v.str(12), "Y": Y.str(12)}


if __name__ == "__main__":
    import argparse
    from concurrent.futures import ProcessPoolExecutor

    if not __debug__:
        raise RuntimeError("Assertions required")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orbits", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    rows = json.loads((ROOT / "results/chua-torus-windows/windows.json").read_text())
    part = [r for r in rows if r["N"] >= 47]
    assert [r["N"] for r in part] == list(range(47, 62))
    with ProcessPoolExecutor(args.jobs) as pool:
        out = list(pool.map(check, [(args.orbits, r) for r in part]))
    print(json.dumps(out, indent=2))
