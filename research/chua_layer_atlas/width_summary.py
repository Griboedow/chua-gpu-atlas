"""Collect fresh interval calculations and count windows beyond binary64."""

import argparse
import json
import math
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

from design import RESULTS, clearance, enclosure, read


def inside64(low, high):
    a = float(low)
    if D(a) <= low:
        a = math.nextafter(a, math.inf)
    return D(a) < high


def collect(cache, proofs):
    source = (RESULTS / "chua-peak-search/peaks.jsonl").read_text().splitlines()
    rows = [json.loads(line) for line in source]
    if len(proofs) != len(rows):
        raise ValueError("missing fixed-parameter verification records")
    forecasts = {r["id"]: r for r in read("chua-width/peaks.json")}
    windows, counts, budget = {}, {}, {}
    for a, p in zip(rows, proofs):
        k = a["K"]
        key = f"K{k}"
        if p["beta"] != a["beta"] or p["full_period_x_maxima"] != k:
            raise ValueError("inconsistent fixed-parameter proof for " + key)
        counts[k] = p["upward_returns"]
        x = json.loads((cache / (key + ".json")).read_text())
        if k == 10 and x != read("chua-contrast/k10.json"):
            raise ValueError("K10 replay differs from standalone verification")
        if (x["peaks"], x["returns"], x["closure"]) != (k, counts[k], a["inv"]):
            raise ValueError(key)
        clearance(a["beta"], x)
        l, L = enclosure(x["lower"]["beta"])
        h, H = enclosure(x["upper"]["beta"])
        if inside64(l, H) != inside64(L, h):
            raise ValueError("insufficient endpoint precision for " + key)
        x["binary64_inside"] = inside64(l, H)
        low, high = enclosure(x["width"])
        f = D(forecasts[key]["interior"])
        if not (low > 0 and max(abs(f / low - 1), abs(f / high - 1)) < D("3e-9")):
            raise ArithmeticError("estimate discrepancy " + key)
        budget[k] = [x["cells"], x["digits"]]
        windows[key] = x
    return {
        "chua-width/budget.json": budget,
        "chua-width/verified.json": windows,
        "chua-design/returns.json": counts,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument(
        "proofs", type=Path, help="JSONL produced by chua_peak_search/verify.py"
    )
    p.add_argument(
        "--write",
        action="store_true",
        help="replace published summaries instead of comparing",
    )
    args = p.parse_args()
    with localcontext() as c:
        c.prec = 400
        output = collect(
            args.cache,
            [json.loads(row) for row in args.proofs.read_text().splitlines()],
        )
    for path, records in output.items():
        dest = RESULTS / path
        data = json.dumps(records, indent=2) + "\n"
        if args.write:
            dest.write_text(data)
        elif dest.read_text() != data:
            raise ValueError("replay differs from " + path)
        print(path, len(records))
    r = list(output["chua-width/verified.json"].values())
    print("No binary64 setting", sum(not a["binary64_inside"] for a in r))
