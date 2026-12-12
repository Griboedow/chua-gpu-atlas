"""Certified beta endpoints of an isolated Chua layer at specified controls."""

import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

from barriers import MESH, PROOF_DPS, Barrier, b, contains, ctx, data, member


def rational(text):
    try:
        return Fraction(text.strip())
    except (ValueError, ZeroDivisionError, OverflowError) as err:
        raise argparse.ArgumentTypeError(
            f"Expected a finite decimal or fraction, got {text!r}"
        ) from err


def arb_fraction(x):
    return b(x.numerator) / x.denominator


def controls(values):
    center = list(map(Fraction, ["9.0075", "-1.285", "2.575"]))
    scales = list(map(Fraction, [".0075", ".015", ".005"]))
    point = [(a - y) / h for a, y, h in zip(values, center, scales, strict=True)]
    if any(abs(x) > 1 for x in point):
        raise ValueError("Outside the certified alpha, h0, h1 control box")
    return point


def endpoint(br, params, mark):
    # The regular duration chart supplies a starting guess. The endpoint
    # contraction itself uses the original neutral equations at exact controls.
    s = list(map(arb_fraction, params))
    for seed in (".55", "0", ".85"):
        P = br.pars([*s, b(mark) * b(seed)])
        chart = br.chart(P)
        try:
            q = chart.refine(br.x, P[-1])[0]
            u = chart.enclose(q, m=mark)
            break
        except ArithmeticError:
            continue
    else:
        raise ArithmeticError(f"Could not enclose the {mark:+d} endpoint of {br.name}")
    tau = (u[br.k] - br.pars([*s, b(0)])[-1]) / br.d[-1]
    assert abs(tau) < 1
    mesh = MESH[br.name]
    index = [min(n - 1, int((1 + x) * n / 2)) for n, x in zip(mesh[:3], params)]
    local = [
        arb_fraction((1 + x) * n - 2 * i - 1) for i, x, n in zip(index, params, mesh)
    ]
    matched = 0
    for j in range(mesh[-1]):
        t = (1 + tau) * mesh[-1] - 2 * j - 1
        if abs(t) > 1:
            continue
        # Recompute the same uniqueness box used in the full mesh proof.
        with ctx.workdps(PROOF_DPS):
            r = [b(1) / n for n in mesh]
            mid = [-1 + (2 * i + 1) * h for i, h in zip([*index, j], r)]
            cell = br.cell(mid, r)
        assert contains(cell, [*local, t], u)
        matched += 1
    assert matched
    return u[-1], tau, chart, u


def query(rows, name, values, with_decay=False):
    ctx.dps = PROOF_DPS
    point = controls(values)
    member(rows[name])
    br = Barrier(rows[name])
    lo, tlo, left, u = endpoint(br, point, -1)
    hi, thi, right, v = endpoint(br, point, 1)
    assert tlo < thi and lo < hi
    result = {
        "id": name,
        "alpha": str(values[0]),
        "h0": str(values[1]),
        "h1": str(values[2]),
        "beta_lower": lo.str(31),
        "beta_upper": hi.str(31),
        "width": (hi - lo).str(31),
    }
    if with_decay:
        from decay import decay

        result["decay"] = {"lower": decay(left, u, -1), "upper": decay(right, v, 1)}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument(
        "--decay",
        action="store_true",
        help="Include local attraction rates near both edges.",
    )
    parser.add_argument("--id", nargs="+", choices=MESH, default=list(MESH))
    parser.add_argument(
        "--controls",
        type=rational,
        nargs=3,
        metavar=("alpha", "h0", "h1"),
        default=[Fraction(9), Fraction(-9, 7), Fraction(18, 7)],
        help="Exact decimal or rational settings. Defaults to 9, -9/7, 18/7.",
    )
    # argparse would otherwise interpret negative fractions as option names.
    args = parser.parse_args(
        [" " + v if re.match(r"^-[.0-9]", v) else v for v in sys.argv[1:]]
    )
    try:
        controls(args.controls)
        rows = data(args.roots)
        results = [query(rows, key, args.controls, args.decay) for key in args.id]
    except (OSError, ValueError, KeyError, TypeError, IndexError) as err:
        parser.error(f"No certified result. Check controls and root data ({err}).")
    except (ArithmeticError, AssertionError) as err:
        parser.error(
            f"No certified result. Interval verification failed ({str(err) or 'check the root data'})."
        )
    print(json.dumps(results, indent=2))
