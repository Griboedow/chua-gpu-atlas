"""Compute and compare the same 380 open windows at a second parameter triple."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from decimal import localcontext
from fractions import Fraction
from functools import partial
from pathlib import Path

from predict_layer import enclosure, predict, records

POINT = tuple(map(Fraction, ("9.015", "-1.30", "2.58")))


def one(record, folder):
    result = predict(record, POINT, folder)
    keys = (
        "id",
        "beta_lower",
        "beta_upper",
        "width",
        "short_beta",
        "min_places",
        "center_beta",
        "center_radius",
    )
    return {k: result[k] for k in keys}


def check(classical, results):
    with localcontext() as c:
        c.prec = 400
        if len(results) != 380 or {r["id"] for r in results} != {
            key
            for key, r in classical.items()
            if key == r["window_chart"] and r["full_box"]
        }:
            raise ValueError("incomplete set of layers")
        for r in results:
            source = classical[r["id"]]
            r["gap_lower_bound"] = str(
                enclosure(r["beta_lower"])[0] - enclosure(source["beta_upper"])[1]
            )
            if not (
                enclosure(r["beta_lower"])[0] - enclosure(source["beta_upper"])[1]
                > Fraction(3913, 100000)
            ):
                raise ArithmeticError("separation bound failed for " + r["id"])
    return {
        "alpha": "9.015",
        "h0": "-1.30",
        "h1": "2.58",
        "windows": sorted(results, key=lambda r: r["id"]),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--cache",
        type=Path,
        required=True,
        help="verified chart files as in predict_layer.py",
    )
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    rows = records()
    chosen = [r for k, r in rows.items() if k == r["window_chart"] and r["full_box"]]
    chosen.sort(key=lambda r: len(r["word"]), reverse=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        out = list(pool.map(partial(one, folder=args.cache), chosen))
    print(json.dumps(check(rows, out), separators=(",", ":")))
