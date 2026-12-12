"""Enclose the absolute values of x at all voltage extrema of a marker."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "chua_layer_atlas"))

import itertools

from flint import arb, arb_mat
from voltage_proof import landmarks, propagate

from validate import normalized


def encode(extrema):
    """Cyclic, phase-independent order. Separate all distinct absolute amplitudes."""
    samples = list(map(abs, extrema))
    order = sorted(range(len(samples)), key=samples.__getitem__)
    gaps = [samples[j] - samples[i] for i, j in itertools.pairwise(order)]
    if not samples[order[0]] > 0 or not all(g > 0 for g in gaps):
        raise ValueError("unresolved absolute rank or zero extremum")
    ranks = [order.index(i) for i in range(len(order))]
    k = order[0]
    return ranks[k:] + ranks[:k]


def margin(samples):
    n = len(samples)
    gaps = [
        abs(abs(x) - abs(samples[(i + d) % n]))
        for i, x in enumerate(samples)
        for d in (2, 5)
        if 2 * d != n
    ]
    assert all(g > 0 for g in gaps)
    lower = arb("1")
    while not all(g > lower for g in gaps):
        lower /= 10
    return float(lower)


def extract(row):
    flights = []
    m = normalized(row, row.get("offsets", (0, 0, 0)), witness=flights)
    extrema = []
    for A, c, yz, start, _, T, *_ in flights:
        init = arb_mat([[start], [yz[0]], [yz[1]]]) - c
        roots = landmarks(A, c, init, T, [])
        prev = arb(0)
        for t, _ in roots:
            assert prev < t < T
            prev = t
            p = propagate(A, init, t)
            extrema.append(p[0, 0] + c[0, 0])
    assert len(extrema) == m["peaks"] * (1 if row["inv"] == -1 else 2)
    ranks = encode(extrema)
    full = extrema + [-x for x in extrema] if row["inv"] == -1 else extrema
    gap = margin(full)
    example = [round(float(x), 10) for x in full]
    assert all(abs(x - arb(str(y))) < arb("1e-10") for x, y in zip(full, example))
    return {
        "id": row["id"],
        "beta": m["beta"],
        "inv": row["inv"],
        "peaks": m["peaks"],
        "ranks": ranks,
        "gap_gt": gap,
        "example": example,
        "offsets": row.get("offsets", []),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for path in sys.argv[1:]:
        data = json.loads(Path(path).read_text(), parse_float=float)
        for row in data:
            if not row["id"].startswith("test"):
                print(json.dumps(extract(row), separators=(",", ":")), flush=True)
