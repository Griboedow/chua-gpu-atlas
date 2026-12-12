"""Certify the classical beta windows of E02 and E09 on a duration grid."""

import argparse
import json
import sys
from fractions import Fraction
from itertools import pairwise
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_separation"))
from words import b, ctx, cycle

# isort: split
from width_arc import FlightChart

# One-based flight number, first and last duration, number of cells.
GRIDS = {
    "E02": (8, "0.7750", "0.7772", 20),
    "E09": (6, "3.0335", "3.0408", 18),
}


def witness(record, row):
    """Enclose the sink on the printed decimal, allowing for central inversion."""
    assert row["id"] == record["id"] and row["beta"] == record["beta"]
    assert (row["inv"] == -1) == record["symmetric"]
    point = row["states"][0]
    sign = Fraction(record["x"]) / Fraction(point[0])
    assert abs(sign) == 1
    for key, x in zip("xyz", point, strict=True):
        assert Fraction(record[key]) == sign * Fraction(str(x))
    with ctx.workdps(110):
        arcs = []
        _, proof = cycle(row, arcs)
        assert proof["status"] == "passed"
        assert proof["full_period_x_maxima"] == record["peaks"]
        assert proof["upward_returns"] == record["returns"]
        return [v for _, _, yz, _, _, t, _, _ in arcs for v in (*yz, t)] + [
            b(record["beta"])
        ]


def inside(box, point):
    return all(x.contains_interior(y) for x, y in zip(box, point, strict=True))


def window(record, row):
    seed = witness(record, row)
    name = record["id"]
    flight, first, last, size = GRIDS[name]
    k = 3 * flight - 1
    chart = FlightChart(b(0), word=row["regions"][::2], s=row["inv"], k=k)
    grid = [b(first) + (b(last) - b(first)) * i / size for i in range(size + 1)]
    guess = seed
    events = []
    matches = 0
    for i, (left, right) in enumerate(pairwise(grid)):
        x, box, pair, mark, _, audit, _ = chart.cell(guess, left, right)
        assert 14 < box[-1] < b("14.7")
        assert (audit["peaks"], audit["returns"]) == (
            record["peaks"],
            record["returns"],
        )
        if i:
            assert inside(box, guess)
        if left < seed[k] < right:
            assert inside(box, seed)
            matches += 1
        if mark:
            # One possible neutral event, with a sign change. Independently
            # enclose the neutral orbit and identify it in this same cell.
            z = chart.enclose(x, m=mark)
            assert left < z[k] < right and inside(box, z)
            events.append((mark, z))
        guess = pair[1]

    assert matches == 1 and [m for m, _ in events] == [1, -1]
    (upper, hi), (lower, lo) = events
    power = 2 if chart.s == -1 else 1
    assert hi[k] < seed[k] < lo[k]
    assert lo[-1] < seed[-1] < hi[-1]
    return {
        "id": name,
        "alpha": "9",
        "h0": "-9/7",
        "h1": "18/7",
        "closure": row["inv"],
        "peaks": audit["peaks"],
        "returns": audit["returns"],
        "beta_lower": lo[-1].str(31),
        "lower_sign": lower**power,
        "beta_upper": hi[-1].str(31),
        "upper_sign": upper**power,
        "width": (hi[-1] - lo[-1]).str(31),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roots", type=Path, required=True, help="Output of seeds.py")
    args = parser.parse_args()
    roots = {r["id"]: r for r in json.loads(args.roots.read_text())}
    records = json.loads((ROOT / "results/chua-design/index.json").read_text())
    design = {r["id"]: r for r in records}
    ctx.dps = 75
    print(json.dumps([window(design[key], roots[key]) for key in GRIDS], indent=2))
