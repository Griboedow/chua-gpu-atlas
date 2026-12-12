"""Numerically estimate widths for compact peak-search seeds, including narrow windows."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_peak_search"))
from verify import reconstruct

from narrow import narrow_window


def expand(row):
    signs, starts, times = reconstruct(row)
    return {
        "id": f"K{row['K']}",
        "inv": row["inv"],
        "beta": row["beta"],
        "regions": [q for s in signs for q in (s, 0)],
        "states": [[signs[i // 2], *yz] for i, yz in enumerate(starts)],
        "t": times,
    }


def one(row, mesh):
    root = expand(row)
    for refinement in [mesh, mesh * 2, mesh * 4]:
        try:
            r = narrow_window(root, mesh=refinement)
            if r["peaks"] != row["K"]:
                raise ValueError("peak mismatch")
            return {
                "K": row["K"],
                "inv": row["inv"],
                "status": r["status"],
                "mesh": refinement,
                "marker_beta": r["beta"],
                "period": r["period"],
                "lower_beta": r["lower"]["beta"],
                "upper_beta": r["upper"]["beta"],
                "width": r["width"],
                "lower_event": r["lower"]["event"],
                "upper_event": r["upper"]["event"],
            }
        except (ValueError, ArithmeticError) as err:
            reason = str(err)
    return {"K": row["K"], "inv": row["inv"], "status": "unresolved", "reason": reason}


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("source", type=Path)
    a.add_argument("K", nargs="*", type=int)
    a.add_argument("--jobs", type=int, default=1)
    a.add_argument("--out", type=Path, required=True)
    a.add_argument("--mesh", type=int, default=1)
    args = a.parse_args()
    rows = [json.loads(line) for line in args.source.read_text().splitlines() if line]
    rows = [row for row in rows if not args.K or row["K"] in args.K]
    if (
        not rows
        or len({r["K"] for r in rows}) != len(rows)
        or (args.K and len(rows) != len(set(args.K)))
    ):
        a.error("empty, duplicate, or missing sample")
    fields = [
        "K",
        "inv",
        "status",
        "mesh",
        "marker_beta",
        "period",
        "lower_beta",
        "upper_beta",
        "width",
        "lower_event",
        "upper_event",
        "reason",
    ]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        pending = [pool.submit(one, r, args.mesh) for r in rows[::-1]]
        data = []
        for job in as_completed(pending):
            res = job.result()
            print(
                res["K"], res.get("reason") or f"{float(res['width']):.9g}", flush=True
            )
            data.append(res)
    with args.out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(data, key=lambda d: d["K"]))
    if any("reason" in r for r in data):
        raise SystemExit("unresolved widths, see CSV")


if __name__ == "__main__":
    main()
