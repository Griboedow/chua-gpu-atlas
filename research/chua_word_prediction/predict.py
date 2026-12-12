"""One word or two equal-peak families. The model runs before the orbit solver.

Example: python predict.py --m 4
Batch: python predict.py --batch --jobs 4 --output predictions.csv
Replay: python predict.py --replay predictions.csv --jobs 4
"""

import argparse
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
from knots import analyze, compare, model_diagram
from lift import solve
from model import BASES, cases, forecast
from verify import check


def pair(m):
    if m < 0:
        raise ValueError("use a nonnegative index")
    return "CRL" + "R" * (2 * m + 3), "CRLRRR" + "LR" * m


def plan_for(word, chart):
    plan = forecast(word, chart)
    predicted = analyze(model_diagram(word))
    if plan["knot"] and predicted["knot"] not in (plan["knot"], "unresolved"):
        raise ArithmeticError("model diagram conflicts with the identity")
    plan["knot"] = plan["knot"] or predicted["knot"]
    return plan


def summarize(plan, row, proof, diagrams):
    knots = [x["knot"] for x in diagrams]
    verdict = (
        "unresolved"
        if "unresolved" in knots
        else "agree"
        if len(set(knots + [plan["knot"]])) == 1
        and len({x["jones"] for x in diagrams}) == 1
        else "disagree"
    )
    data = {k: v for k, v in plan.items() if k not in ("braid", "strands")}
    return dict(
        **data,
        beta=row["beta"],
        period=row["period"],
        interval="passed",
        y_order=proof["ordered"],
        y_code=proof["observed"],
        **{f"orbit_{i}": d["knot"] for i, d in enumerate(diagrams[1:], 1)},
        views="/".join(str(x["view"]) for x in diagrams[1:]),
        jones=diagrams[0]["jones"],
        comparison=verdict,
    )


def evaluate(task):
    plan, saved = task
    w, c = plan["word"], plan["chart"]
    row = solve(w, c)
    if saved is not None:
        for field in ("beta", "period"):
            if abs(Decimal(row[field]) - Decimal(saved[field])) > Decimal("1e-30"):
                raise ArithmeticError(f"{c} {w} {field} not reproduced")
            row[field] = saved[field]
    proof = check(row, c, w)
    result = summarize(plan, row, proof, compare(row, w))
    if saved is not None and {k: str(v) for k, v in result.items()} != saved:
        raise ArithmeticError(f"replay mismatch at {c} {w}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--m", type=int, help="two families indexed by m >= 0")
    source.add_argument("--word", help="critical word, e.g. CRLLLRL")
    source.add_argument("--batch", action="store_true")
    source.add_argument("--replay", type=Path)
    parser.add_argument(
        "--chart", choices=BASES, default="S08", help="for a single word or pair"
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--output", type=Path)
    a = parser.parse_args()
    if a.jobs < 1 or (a.m is not None and a.m < 0):
        parser.error("use positive jobs and a nonnegative index")
    if a.replay and a.output and a.output.resolve() == a.replay.resolve():
        parser.error("use a fresh output file for replay")
    if a.word == "C":
        parser.error("C is the short return itself. Supply a longer word.")
    if a.batch or a.replay:
        requests = [(w, c) for w in cases() for c in BASES]
    elif a.word:
        requests = [(a.word, a.chart)]
    else:
        requests = [(w, a.chart) for w in dict.fromkeys(pair(a.m))]
    # Complete every symbolic forecast before solving any Chua equation.
    plans = [plan_for(w, c) for w, c in requests]
    saved = [None] * len(plans)
    if a.replay:
        with a.replay.open(newline="") as stream:
            saved = list(csv.DictReader(stream))
        if [(r["word"], r["chart"]) for r in saved] != requests:
            raise ValueError("missing, reordered, or additional rows")
    if len(plans) <= 2:
        for p in plans:
            print(
                f"Forecast {p['chart']} {p['word']}  K={p['peaks']}  "
                f"returns={p['upward_returns']}  symmetric={p['symmetric']}  "
                f"knot={p['knot']}",
                flush=True,
            )
    else:
        print(f"{len(plans)} symbolic predictions ready", flush=True)
    stream = a.output.open("w", newline="") if a.output else None
    try:
        with ProcessPoolExecutor(max_workers=a.jobs) as pool:
            jobs = [pool.submit(evaluate, task) for task in zip(plans, saved)]
            failed = 0
            writer = None
            for plan, job in zip(plans, jobs):
                try:
                    row = job.result()
                except (ValueError, ArithmeticError, AssertionError, RuntimeError) as e:
                    failed += 1
                    print(
                        plan["chart"],
                        plan["word"],
                        "unresolved",
                        repr(e),
                        file=sys.stderr,
                        flush=True,
                    )
                    continue
                failed += row["comparison"] != "agree"
                if stream:
                    if not writer:
                        writer = csv.DictWriter(
                            stream, fieldnames=row.keys(), lineterminator="\n"
                        )
                        writer.writeheader()
                    writer.writerow(row)
                    stream.flush()
                print(
                    f"{row['chart']} {row['word']}  beta={row['beta']}  "
                    f"T={row['period']}  interval={row['interval']}  "
                    f"knot={row['orbit_1']} / {row['orbit_2']}  {row['comparison']}",
                    flush=True,
                )
            print(f"{len(plans) - failed}/{len(plans)} passed")
    finally:
        if stream:
            stream.close()
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
