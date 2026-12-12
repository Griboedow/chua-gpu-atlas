"""Identify repeated certified roots at exactly equal decimal beta."""

import argparse
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_separation"))
from words import ctx, cycle, solve


def read(name):
    return json.loads((ROOT / "results" / name).read_text())


def shooting(row):
    return {k: row[k] for k in ("beta", "inv", "regions", "states", "t")}


def check_pair(card, word, root, boxes, more):
    left, right = card["id"], word["id"]
    chart, code = right.split("_")
    second = solve(code, chart)
    assert second["id"] == right and root["id"] == left
    seed = shooting(root)
    assert seed == shooting(second)
    blob = json.dumps(seed, sort_keys=True, separators=(",", ":")).encode()
    ctx.dps = 110
    _, cert = cycle(root)
    assert cert["status"] == "passed"
    signs = []
    for record, proved in ((card, boxes[left]), (word, more[right])):
        s = proved["sign"]
        assert s in (-1, 1)
        assert s == 1 or seed["inv"] == 1
        assert record["beta"] == proved["beta"] == seed["beta"]
        assert record["symmetric"] == proved["symmetric"] == (seed["inv"] == -1)
        assert record["peaks"] == proved["peaks"] == cert["full_period_x_maxima"]
        assert record["returns"] == proved["returns"] == cert["upward_returns"]
        for key, x in zip("xyz", seed["states"][0], strict=True):
            assert Fraction(record[key]) == Fraction(proved[key]) == s * Fraction(x)
        signs.append(s)
    return {
        "card": left,
        "word": right,
        "sign": signs[0] * signs[1],
        "beta": seed["beta"],
        "flights": cert["flights"],
        "seed_sha256": hashlib.sha256(blob).hexdigest(),
    }


def identify(roots):
    rows = read("chua-design/index.json")
    boxes = read("chua-robust/boxes.json")
    more = read("chua-robust/more.json")
    assert len({r["id"] for r in rows}) == len(rows) == 538
    groups = defaultdict(dict)
    for r in rows:
        group = groups[Fraction(r["beta"])]
        assert r["source"] not in group
        group[r["source"]] = r
    results = []
    for group in groups.values():
        if len(group) == 1:
            continue
        assert set(group) == {"card", "word"}
        c = group["card"]
        results.append(check_pair(c, group["word"], roots[c["id"]], boxes, more))
    assert len(groups) == 519 and len(results) == 19
    assert {r["card"] for r in results if r["sign"] < 0} == {"A02", "A04"}
    return sorted(results, key=lambda x: x["card"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--roots", type=Path, required=True, help="Output of seeds.py")
    a = p.parse_args()
    roots = {r["id"]: r for r in json.loads(a.roots.read_text())}
    print(json.dumps(identify(roots), indent=2))
