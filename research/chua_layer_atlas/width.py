"""Estimate a stability window from interior orbits, without solving for its edges.

Both prediction paths use the lossless classical slice. Reference endpoint
files are opened by the score command only. See results/chua-width/README.md.
"""

import argparse
import csv
import json
import math
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, localcontext
from functools import partial
from pathlib import Path

from flint import arb as R
from flint import arb_mat as Mat
from flint import ctx

from narrow import blocksolve, equations, evaluate
from peak_windows import expand

RESULTS = Path(__file__).resolve().parents[2] / "results"


def prediction(row, *, extra=0, quadrature=True):
    """Input is one classical marker, in expanded or compact form."""
    if "K" in row:
        row = expand(row)
    if "offsets" in row or "params" in row:
        raise ValueError("use a classical marker")
    word, sign = row["regions"][::2], row["inv"]
    n = len(row["t"])
    h = 3 * n
    lam = R(-sign) / 2
    if n != 2 * len(word) or sign not in (-1, 1):
        raise ValueError("invalid flight record")
    with ctx.workdps(125 + n + extra):
        target = R(10) ** -(79 + n // 2 + extra // 2)

        def solve(p, q=None):
            for _ in range(14):
                if q is None:
                    f, j, d = equations(p, word, lam, sign)
                    d *= sign
                else:
                    f, j, d = evaluate(p, word, sign, q)
                if max(abs(x) for x in f.entries()) < target:
                    break
                dx = blocksolve(j.mid(), f.mid(), n, sign)
                p = [(u - v).mid() for u, v in zip(p, dx)]
            else:
                raise ArithmeticError("Newton residual")
            if not (abs(d) < 1 and all(t > 0 for t in p[2:-1:3])):
                raise ArithmeticError("invalid times or determinant")
            if q is None:
                q = ((lam + d / lam) / (1 + d)).mid()
                _, j, d = evaluate(p, word, sign, q)
            if not abs(q) < 1:
                raise ArithmeticError("outside strict Schur region")
            g = Mat(h + 1, 1)
            g[h, 0] = 1 + d
            tangent = blocksolve(j.mid(), g.mid(), n, sign)
            return p, q, tangent

        p = [
            R(str(v)).mid()
            for X, t in zip(row["states"], row["t"])
            for v in [*X[1:], t]
        ] + [R(row["beta"]).mid()]
        origin = solve(p)
        if max(abs(x - y) for x, y in zip(p, origin[0])) > R("1e-7"):
            raise ArithmeticError("different marker")
        _, q, v = origin
        width = 2 * abs(v[-1]) / (1 - q)
        fmt = lambda u: u.mid().str(32, radius=False)
        out = dict(id=row["id"], q=fmt(q), slope=fmt(v[-1]), tangent=fmt(width))
        if not quadrature:
            return out

        def walk(start, t, depth=0):
            p, q, v = start
            ds = [x * (t - q) for x in v]
            guess = [(x + dx).mid() for x, dx in zip(p, ds)]
            try:
                sol = solve(guess, t)
                error = max(abs(x - y) for x, y in zip(guess, sol[0]))
                if (
                    error <= max(map(abs, ds)) / 3
                    and sol[2][-1] * v[-1] > 0
                    and (sol[0][-1] - p[-1]) * ds[-1] > 0
                ):
                    return sol
            except (ArithmeticError, ValueError):
                pass
            if depth >= 9:
                raise ArithmeticError("no regular continuation to interior node")
            mid = walk(start, ((q + t) / 2).mid(), depth + 1)
            return walk(mid, t, depth + 1)

        # Gauss-Legendre on [-1,1]. Stay away from both boundary events.
        a = (R(3) / 5).sqrt().mid()
        center = walk(origin, R(0))
        left = walk(origin if q < 0 else center, -a)
        right = walk(origin if q > 0 else center, a)
        slopes = [abs(e[2][-1]) for e in (left, center, right)]
        out["interior"] = fmt((5 * slopes[0] + 8 * slopes[1] + 5 * slopes[2]) / 9)
        return out


def bounds():
    for path in ["peak_windows.csv", "forecast.csv"]:
        with (RESULTS / "chua-layer-forecast" / path).open() as fp:
            for r in csv.DictReader(fp):
                if "K" in r:
                    yield "K" + r["K"], [r["lower_beta"], r["upper_beta"]], r["width"]
                else:
                    clean = lambda s: s.strip("[]").split()[0]
                    yield (
                        r["id"],
                        [clean(r[k]) for k in ("lower", "upper")],
                        clean(r["separation"]),
                    )


def score(rows):
    truth = {key: (lohi, w) for key, lohi, w in bounds()}
    result = {}
    if not rows or len(set(r["id"] for r in rows)) != len(rows):
        raise ValueError("missing or duplicate forecasts")
    with localcontext() as c:
        c.prec = 200
        for r in rows:
            (lo, hi), width = truth[r["id"]]
            a, b, w = map(Decimal, [lo, hi, width])
            if not (a < b and abs((b - a) / w - 1) < Decimal("1e-10")):
                raise ValueError("inconsistent endpoint data")
            x = float(a)
            if Decimal(x) <= a:
                x = math.nextafter(x, math.inf)
            result[r["id"]] = dict(
                width=width,
                binary64_inside=Decimal(x) < b,
                **{
                    k: format(abs(Decimal(r[k]) / w - 1), ".8e")
                    for k in ("tangent", "interior")
                    if k in r
                },
            )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["predict", "score"])
    parser.add_argument(
        "file",
        type=Path,
        help="Seeds JSON or peaks JSONL for predict, saved predictions JSON for score",
    )
    parser.add_argument("--only", nargs="+")
    parser.add_argument("--extra", type=int, default=0)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--tangent-only", action="store_true")
    args = parser.parse_args()
    raw = args.file.read_text()
    data = (
        [json.loads(r) for r in raw.splitlines() if r]
        if args.file.suffix == ".jsonl"
        else json.loads(raw)
    )
    if args.only:
        data = [r for r in data if r.get("id", "K" + str(r.get("K"))) in args.only]
    if not data or (args.only and len(data) != len(set(args.only))) or args.extra < 0:
        parser.error("check requested records and precision")
    if args.mode == "predict":
        with ProcessPoolExecutor(args.jobs) as pool:
            run = partial(
                prediction, extra=args.extra, quadrature=not args.tangent_only
            )
            results = list(pool.map(run, data))
    else:
        results = score(data)
    print(json.dumps(results, indent=2))
