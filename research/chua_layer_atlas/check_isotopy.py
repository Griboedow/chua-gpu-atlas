"""Recompute isotopy certificates and attempt knot naming on the exact polygons."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))

from knots import analyze
from polygon import integer_diagram

from isotopy import certify_polygon


def check(row, normalized=False):
    """Treat the ODE certificate and diagram simplification independently."""
    try:
        if normalized:
            from validate import normalized as validate_marker

            witness = []
            if "params" in row and "offsets" not in row:
                raise ValueError("supply exact offsets for shifted parameters")
            marker = validate_marker(
                row, row.get("offsets", (0, 0, 0)), witness=witness
            )
            xyz, summary = certify_polygon(row, witness=witness)
            summary.update(
                source="normalized",
                beta=marker["beta"],
                peaks=marker["peaks"],
                parameter_radius=marker["radius"],
                qr=marker["qr"],
            )
        else:
            xyz, summary = certify_polygon(row)
        if "offsets" in row:
            summary["offsets"] = row["offsets"]
    except (AssertionError, ArithmeticError, ValueError, RuntimeError) as error:
        return {"id": row["id"], "status": "unresolved", "reason": repr(error)}
    summary["knot"] = "unresolved"
    for v in (3, 1, 2, 0):
        try:
            link = integer_diagram(xyz, v)
            result = analyze(link)
        except (ValueError, RuntimeError, AssertionError) as error:
            print(row["id"], v, repr(error), file=sys.stderr, flush=True)
            continue
        summary.update(
            view=v,
            raw=result["raw"],
            crossings=result["crossings"],
            knot=result["knot"],
            jones=result["jones"],
        )
        if result["knot"] != "unresolved":
            break
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seeds", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--id", action="append")
    parser.add_argument(
        "--normalized",
        action="store_true",
        help="enclose the exact multiplier marker instead of holding beta fixed",
    )
    args = parser.parse_args()
    if args.output.resolve() == args.seeds.resolve():
        parser.error("output would overwrite input seeds")
    rows = json.loads(args.seeds.read_text(), parse_float=str)
    if args.id:
        rows = [row for row in rows if row["id"] in args.id]
        if len(rows) != len(set(args.id)):
            parser.error("missing or duplicate id")
    if not rows:
        parser.error("empty input")
    for row in rows:
        for x in row["states"]:
            a = Decimal(str(x[0]))
            if a not in (-1, 1):
                parser.error("flight starts must lie on switching planes")
            x[0] = int(a)
    results = []
    with ProcessPoolExecutor(args.jobs) as pool:
        for record in pool.map(partial(check, normalized=args.normalized), rows):
            print(record["id"], record["status"], record.get("knot"), flush=True)
            results.append(record)
    args.output.write_text(
        "[\n"
        + ",\n".join(json.dumps(r, separators=(",", ":")) for r in results)
        + "\n]\n"
    )
    if any(
        r["status"] != "certified" or r.get("knot") == "unresolved" for r in results
    ):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
