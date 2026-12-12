"""Generate interior predictions for all archived critical words from their addresses.

The proposal step uses only chart and word. The separate comparison command
reads the archived periods and parameters. A diagram name from the word
experiment is a numerical classification, distinct from an isotopy proof.
"""

import argparse
import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from lift import solve

from narrow import narrow_window
from width import RESULTS, prediction


def targets():
    for name in ["predictions", "pair-55"]:
        with (RESULTS / "chua-word-prediction" / (name + ".csv")).open() as fp:
            yield from csv.DictReader(fp)


def estimate(address):
    chart, word = address
    r = solve(word, chart)
    out = prediction(r)
    x, y, z = r["states"][0]
    return dict(**out, beta=r["beta"], period=r["period"], x=int(x), y=y, z=z)


def holdout(item):
    i, r = item
    chart, word = r["id"].split("_")
    start = solve(word, chart)
    edges = None
    for mesh in (1, 2, 4, 8):
        try:
            edges = narrow_window(start, digits=64, mesh=mesh)
            break
        except (ValueError, ArithmeticError) as err:
            reason = str(err)
    if edges is None:
        return dict(id=r["id"], unresolved=reason)
    w = Decimal(edges["width"])
    return dict(
        id=r["id"],
        mesh=mesh,
        width=str(w),
        **{
            k: format(abs(Decimal(r[k]) / w - 1), ".8e")
            for k in ("tangent", "interior")
        },
    )


def compare(rows):
    if len(rows) != len(list(targets())):
        raise ValueError("wrong number of marker estimates")
    for a, r in zip(targets(), rows):
        if (
            r["id"] != a["chart"] + "_" + a["word"]
            or a["interval"] != "passed"
            or a["comparison"] != "agree"
            or any(
                abs(Decimal(a[k]) - Decimal(r[k])) > Decimal("1e-30")
                for k in ["period", "beta"]
            )
        ):
            raise ValueError(r["id"] + " disagrees with the verified marker")
    # Preselected indices, including the two 55-peak examples. Zero based.
    return [(i, r) for i, r in enumerate(rows) if i % 10 == 7 or i >= 387]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compare", type=Path)
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        if args.compare:
            results = pool.map(holdout, compare(json.loads(args.compare.read_text())))
        else:
            results = pool.map(estimate, [(r["chart"], r["word"]) for r in targets()])
        print("[")
        for i, r in enumerate(results):
            print(("," if i else "") + json.dumps(r, separators=(",", ":")), flush=True)
        print("]")
