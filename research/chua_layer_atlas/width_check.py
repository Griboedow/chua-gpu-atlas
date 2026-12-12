"""Replay interval continuation from interior seeds, including the K10 doubled branch."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from contrast import certify
from peak_windows import expand
from width import RESULTS


def verify(item):
    r, steps, digits = item
    k = r["K"]
    if k == 10:
        from contrast_flip import certify_flip

        out = certify_flip(expand(r))
        if (steps, digits) != (out["cells"], out["digits"]):
            raise ValueError("the K10 budget is fixed in contrast_flip.py")
    else:
        out = certify(expand(r), steps, digits)
    if out["peaks"] != k:
        raise ArithmeticError("unexpected peak count")
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument(
        "--cache", type=Path, required=True, help="Directory for fresh certificates"
    )
    p.add_argument(
        "--budget",
        type=Path,
        default=RESULTS / "chua-width/budget.json",
        help="JSON mapping K to [cells,digits]",
    )
    p.add_argument("--only", nargs="+", type=int)
    args = p.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    data = [
        json.loads(line)
        for line in (RESULTS / "chua-peak-search/peaks.jsonl").read_text().splitlines()
    ]
    budget = json.loads(args.budget.read_text())
    selected = set(args.only or [r["K"] for r in data])
    if not selected <= {r["K"] for r in data} or not selected <= set(map(int, budget)):
        p.error("missing data or proof budget")
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = {}
        for r in data:
            k = r["K"]
            if args.only and k not in args.only:
                continue
            m, d = budget[str(k)]
            futures[pool.submit(verify, (r, m, d))] = (k, m, d)
        if not futures:
            p.error("empty selection")
        failed = []
        for f in as_completed(futures):
            k, m, d = futures[f]
            try:
                out = f.result()
                (args.cache / f"K{k}.json").write_text(json.dumps(out, indent=2) + "\n")
                print(k, m, d, out["width"], flush=True)
            except (ArithmeticError, AssertionError, ValueError) as e:
                failed.append(k)
                print("failed", k, m, d, str(e)[:90], flush=True)
        if failed:
            raise SystemExit("Selected budget unresolved at " + str(sorted(failed)))
