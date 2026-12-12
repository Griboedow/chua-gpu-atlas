"""Forecast a real multiplier marker from base seeds, then certify the endpoint.

Example from this directory, after running seeds.py >/tmp/roots.json:
    python accuracy.py /tmp/roots.json --direction 0.006 -0.00035 0.00027 --jobs 4

For path fraction a in [0,1], use segment i=min(floor(steps*a),steps-1).
beta_coefficients[i] lists the constant term first, in powers of steps*a-i.
Intermediate evaluations are numerical. Only a=1 receives error bounds for
beta and the full period at the exact marker. The tolerance applies to beta.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, Inexact, localcontext
from functools import partial
from pathlib import Path

from flint import arb, ctx

from precise import precise
from validate import normalized, patch


def forecast(row, direction, *, order=18, digits=110, tolerance="1e-32", limit=64):
    """Select the step count from the Taylor terms alone, before any target solve."""
    if len(direction) != 3 or not all(Decimal(str(v)).is_finite() for v in direction):
        raise ValueError("supply three finite offsets")
    if order < 1 or digits < 60 or limit < 1 or not 0 < Decimal(tolerance) < 1:
        raise ValueError("invalid order, working precision, step limit or tolerance")
    if "offsets" in row or "params" in row:
        raise ValueError("expected a base seed")
    direction = list(map(str, direction))
    steps = 1
    while steps <= limit:
        try:
            p = precise(
                row, direction, order, digits, steps=steps, cutoff=tolerance, jets=True
            )
            return dict(p, digits=digits, tolerance=tolerance, nodes=2 * order + 8)
        except (ArithmeticError, ValueError) as exc:
            last = exc
            steps *= 2
    raise ArithmeticError(f"{row['id']}: unresolved within {limit} steps ({last})")


def predicted_period(p):
    """Sum the frozen decimal flight times exactly. Inversion closes a half orbit."""
    times = list(map(Decimal, p["t"]))
    with localcontext() as dc:
        span = max(t.adjusted() for t in times) - min(
            t.as_tuple().exponent for t in times
        )
        dc.prec = max(180, span + len(str(len(times))) + 3)
        dc.traps[Inexact] = True
        return str(sum(times) * (2 if p["inv"] == -1 else 1))


def upper(value):
    """An outward decimal endpoint for a positive Arb upper bound."""
    with ctx.workdps(max(125, ctx.dps)):
        x = arb(value)
        if not x.is_finite() or not x > 0:
            raise ArithmeticError("expected a positive finite bound")
        mid, rad, exponent = x.mid_rad_10exp(12)
        return str(Decimal(f"{mid + rad}e{exponent}"))


def check(p):
    """Independently certify the frozen decimal and the nearby exact marker."""
    if not __debug__:
        raise RuntimeError("interval checks require Python assertions")
    with ctx.workdps(max(125, p["digits"])):
        return _check(p)


def _check(p):
    period = predicted_period(p)
    offsets = p["offsets"]
    witness = []
    m = normalized(p, offsets, witness=witness)
    # The normalized summary prints only 30 digits. The first flight's
    # matrix contains the full interval as A[2,1] = -beta.
    beta = -witness[0][0][2, 1]
    enclosure = beta.str(50)
    printed = arb(enclosure)
    assert printed.contains(beta) and printed.overlaps(arb(m["beta"]))
    error = upper(abs(printed - arb(p["beta"])).abs_upper())
    if not Decimal(error) < Decimal(p["tolerance"]):
        raise ArithmeticError(
            f"{p['id']}: marker error bound {error} exceeds tolerance"
        )
    # Flight durations in the normalized witness include the shooting
    # radii and circuit uncertainty. Bound the serialized enclosure too.
    duration = sum(arc[5] for arc in witness) * (2 if p["inv"] == -1 else 1)
    marker_period = duration.str(50)
    full = arb(marker_period)
    assert full.contains(duration) and full.overlaps(arb(m["period"]))
    period_error = upper(abs(full - arb(period)).abs_upper())
    fixed = patch(p, offsets)
    assert m["peaks"] == fixed["full_period_x_maxima"]
    assert m["returns"] == fixed["upward_returns"]
    return {
        "id": p["id"],
        "offsets": offsets,
        "mark": p["mark"],
        "method": "Taylor expansion of the signed multiplier equation by Cauchy quadrature",
        "order": p["order"],
        "digits": p["digits"],
        "nodes": p["nodes"],
        "steps": p["steps"],
        "tolerance": p["tolerance"],
        "last_term": p["last_term"],
        "beta_coefficients": p["beta_coefficients"],
        "predicted_beta": p["beta"],
        "marker_beta": enclosure,
        "beta_error_upper": error,
        "shooting_error_upper": upper(m["max_error_upper"]),
        "marker_ratio_upper": upper(m["ratio_upper"]),
        "fixed_ratio_upper": upper(fixed["krawczyk_ratio_upper"]),
        "peaks": m["peaks"],
        "returns": m["returns"],
        "predicted_period": period,
        "marker_period": marker_period,
        "period_error_upper": period_error,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--direction", nargs=3, required=True)
    parser.add_argument("--id", nargs="+")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--order", type=int, default=18)
    parser.add_argument("--digits", type=int, default=110)
    parser.add_argument("--tolerance", default="1e-32")
    parser.add_argument("--limit", type=int, default=64)
    args = parser.parse_args()
    rows = json.loads(args.input.read_text())
    if args.id:
        rows = [r for r in rows if r["id"] in args.id]
        if set(args.id) - {r["id"] for r in rows}:
            parser.error("missing id")
    if not rows or len({r["id"] for r in rows}) != len(rows):
        parser.error("expected a nonempty selection of unique IDs")
    predict = partial(
        forecast,
        direction=args.direction,
        order=args.order,
        digits=args.digits,
        tolerance=args.tolerance,
        limit=args.limit,
    )
    # Freeze all predictions before the first independent check.
    with ProcessPoolExecutor(args.jobs) as pool:
        predictions = list(pool.map(predict, rows))
        result = list(pool.map(check, predictions))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
