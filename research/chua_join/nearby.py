"""Connect distinct, very close decimal design settings by one sink tube."""

import argparse
import json
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_separation"))
from words import b, certify, ctx, cycle, expand, solve


def source(entry, roots, peaks):
    name = entry["id"]
    if entry["source"] == "card":
        return roots[name]
    if entry["source"] == "word":
        family, code = name.split("_")
        return solve(code, family)
    assert name.startswith("K")
    return expand(peaks[name])


def check(a, c, roots, peaks):
    left = source(a, roots, peaks)
    right = source(c, roots, peaks)
    ctx.dps = 190
    assert left["inv"] == right["inv"] and len(left["regions"]) == len(right["regions"])
    tubes = []
    for entry, row in ((a, left), (c, right)):
        arcs = []
        assert entry["beta"] == row["beta"]
        ctx.dps = 190 if row["id"].startswith("K") else 110
        cycle(row, arcs)
        tubes.append(arcs)
    ctx.dps = 190
    long = []
    cert = certify(
        {"code": left["regions"][::2], "symmetric": left["inv"] == -1},
        {
            "beta": left["beta"],
            "starts_yz": [p[1:] for p in left["states"]],
            "times": left["t"],
        },
        qr="1e-22",
        br="1e-35",
        witness=long,
    )
    assert cert["status"] == "passed"
    assert b(left["beta"], "1e-35").contains_interior(b(right["beta"]))
    signs = []
    shifts = []
    for entry, row, arcs in ((a, left, tubes[0]), (c, right, tubes[1])):
        sign = Fraction(entry["x"]) / Fraction(row["states"][0][0])
        assert sign in (1, -1)
        start = (
            row["states"][0]
            if not row["id"].startswith("K")
            else [row["states"][0][0], *peaks[row["id"]]["yz"]]
        )
        for key, z in zip("xyz", start):
            assert Fraction(entry[key]) == sign * Fraction(str(z))
        signs.append(int(sign))
        shift = next(
            (
                d
                for d in range(0, len(arcs), 2)
                if all(
                    u[3:5] == v[3:5]
                    and u[6:] == v[6:]
                    and all(x.contains_interior(y) for x, y in zip(u[2], v[2]))
                    for u, v in zip(long, arcs[d:] + arcs[:d], strict=True)
                )
            ),
            None,
        )
        assert shift is not None
        shifts.append(shift)
    return {
        "a": a["id"],
        "b": c["id"],
        "sign": signs[0] * signs[1],
        "shifts": shifts,
        "beta_a": a["beta"],
        "beta_b": c["beta"],
        "tube_radius": cert["beta_radius"],
        "section_radius": cert["box_radius"],
        "inclusion_ratio": b(cert["krawczyk_ratio_upper"]).str(10),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roots", type=Path, required=True)
    args = parser.parse_args()
    roots = {r["id"]: r for r in json.loads(args.roots.read_text())}
    peaks = {
        "K" + str(r["K"]): r
        for r in map(
            json.loads,
            (ROOT / "results/chua-peak-search/peaks.jsonl").read_text().splitlines(),
        )
    }
    records = json.loads((ROOT / "results/chua-design/index.json").read_text())
    hits = [
        (a, c)
        for a, c in combinations(records, 2)
        if 0 < abs(Fraction(a["beta"]) - Fraction(c["beta"])) < Fraction(1, 10**35)
    ]
    assert len(hits) == 5
    print(json.dumps([check(a, c, roots, peaks) for a, c in hits], indent=2))


if __name__ == "__main__":
    main()
