"""Nonuniform Taylor steps toward a difficult multiplier marker.

A floating-point pilot chooses an interior starting point. The final
Taylor step uses higher precision and no correction at the target.
"""

import argparse
import json
from decimal import Decimal, localcontext

import numpy as np
from flint import arb as b
from flint import ctx

from accuracy import upper
from forecast import forecast
from precise import segment
from validate import data, equations, norm, normalized, patch, shifted

SHIFT = ("0.006", "-0.00035", "0.00027")
FRACTIONS = ("0.4", "0.435", "0.437", "0.43725")


def offsets(direction, fraction):
    return [str(Decimal(v) * fraction) for v in direction]


def pilot(row, direction, target):
    """Halve on failure, try doubling after success, reserve a final short step."""
    current, step = Decimal(0), target
    for attempt in range(1, 513):
        try:
            candidate = forecast(row, offsets(direction, step))
            if candidate["residual"] < 1e-10 and candidate["last_term"] < 1e-11:
                final = current + step == target
                if final:
                    # Use the trial only for step selection. Travel 15/16
                    # of this step, leaving the endpoint for the Taylor jet.
                    step *= Decimal(15) / 16
                    candidate = forecast(row, offsets(direction, step))
                current += step
                candidate.pop("params")
                candidate["offsets"] = offsets(direction, current)
                row = candidate
                if final:
                    return row, current, attempt
                step = min(2 * step, target - current)
                continue
        except (ValueError, np.linalg.LinAlgError, FloatingPointError):
            pass
        step /= 2
        if step < Decimal("1e-13"):
            break
    raise ArithmeticError("pilot did not resolve this target")


def refine_start(row):
    """Numerical Newton corrections only at the interior expansion point."""
    word, s = data(row)
    field = shifted(row["offsets"])
    p = [b(str(v)).mid() for X, t in zip(row["states"], row["t"]) for v in [*X[1:], t]]
    p.append(b(str(row["beta"])).mid())
    for _ in range(10):
        F, J, _ = equations(p, word, b(-s) / 2, s, field_fn=field)
        if norm(F) < b("1e-65"):
            return p
        correction = J.mid().solve(F.mid())
        if not norm(correction) < b("1e-5"):
            raise ArithmeticError("large correction at expansion point")
        p = [(v - d).mid() for v, d in zip(p, correction.entries())]
    raise ArithmeticError("cannot refine the interior expansion point")


def adaptive(row, direction, fraction, order=16):
    """Predict an orbit at a given positive fraction of a three-parameter shift."""
    if len(direction) != 3 or "offsets" in row or "params" in row:
        raise ValueError("use a base marker and three decimal increments")
    word, s = data(row)
    if float(row.get("mark", -s / 2)) != -s / 2:
        raise ValueError("expected the standard marker")
    with localcontext() as dc, ctx.workdps(120):
        dc.prec = 100
        target = Decimal(fraction)
        if not 0 < target <= 1 or order < 1:
            raise ValueError("use 0 < fraction <= 1 and positive order")
        start, left, attempts = pilot(row, direction, target)
        p = refine_start(start)
        base = [b(v) for v in start["offsets"]]
        delta = [b(v) for v in offsets(direction, target - left)]
        end, _, last = segment(p, word, s, b(-s) / 2, base, delta, order, False)
        if not last < b("1e-26"):
            raise ArithmeticError("unresolved final Taylor step")

        def dec(x):
            if not x.is_finite():
                raise ArithmeticError("nonfinite Taylor prediction")
            return x.str(55, radius=False)

        return {
            "id": row["id"],
            "regions": row["regions"],
            "inv": s,
            "states": [
                [word[i // 2], dec(end[3 * i]), dec(end[3 * i + 1])]
                for i in range(len(row["t"]))
            ],
            "t": list(map(dec, end[2::3])),
            "beta": dec(end[-1]),
            "offsets": offsets(direction, target),
            "fraction": str(target),
            "expansion_fraction": str(left),
            "pilot_attempts": attempts,
            "order": order,
            "last_term": dec(last),
        }


def verify(prediction):
    """Independently verify both the decimal setting and the multiplier marker."""
    direction = prediction["offsets"]
    fixed = patch(prediction, direction)
    witness = []
    marker = normalized(prediction, direction, witness=witness)
    # The first flight's coefficient of y in z' is exactly -beta.
    beta = -witness[0][0][2, 1]
    enclosure = beta.str(55)
    printed = b(enclosure)
    assert printed.contains(beta) and printed.overlaps(b(marker["beta"]))
    error = upper(abs(printed - b(prediction["beta"])).abs_upper())
    assert marker["peaks"] == fixed["full_period_x_maxima"]
    assert marker["returns"] == fixed["upward_returns"]
    return {
        **{
            k: prediction[k]
            for k in (
                "fraction",
                "expansion_fraction",
                "pilot_attempts",
                "order",
                "offsets",
            )
        },
        "predicted_beta": prediction["beta"],
        "marker_beta": enclosure,
        "beta_error_upper": error,
        "marker_period": marker["period"],
        "fixed_period": fixed["full_period"],
        "peaks": marker["peaks"],
        "returns": marker["returns"],
        "marker_ratio_upper": upper(marker["ratio_upper"]),
        "fixed_ratio_upper": upper(fixed["krawczyk_ratio_upper"]),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("interval verification requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=argparse.FileType("r"))
    parser.add_argument("--id", default="word14_23")
    parser.add_argument("--fractions", nargs="+", default=FRACTIONS)
    parser.add_argument("--direction", nargs=3, default=SHIFT)
    args = parser.parse_args()
    (row,) = [item for item in json.load(args.input) if item["id"] == args.id]
    forecasts = [adaptive(row, args.direction, a) for a in args.fractions]
    report = {
        "id": row["id"],
        "base_beta": row["beta"],
        "direction": args.direction,
        "checks": [verify(f) for f in forecasts],
    }
    print(json.dumps(report, indent=2, allow_nan=False))
