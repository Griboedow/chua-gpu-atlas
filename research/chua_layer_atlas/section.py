"""Find sinks from an outward section point. No word, trajectory or marker required.

The first pass only supplies seeds. Only a successful fixed-parameter
interval proof is reported. See docs/chua-layer-forecast.md for coverage.
"""

import argparse
from fractions import Fraction
import json

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from validate import patch, shifted


def estimates(K, beta, y, z, offsets, level, start=1):
    """Generate finite prefixes by following the affine flow. All times positive."""
    field = shifted(offsets)
    step = b(1) / (level + 4)
    remaining = 23 * K * (level + 4) + 4 * K
    X = mat([[start], [b(y)], [b(z)]])
    side = start
    states, times, regions = [], [], []
    for i in range(4 * K):
        outside = i % 2 == 0
        region = side if outside else 0
        A, c = field(b(beta), region)
        if (1 if outside else -1) * side * (A * (X - c))[0, 0] <= 0:
            return
        E = (A * step).exp().mid()
        p = (X - c).mid()

        def past(q, c=c, side=side, outside=outside):
            a = (q[0, 0] + c[0, 0]).mid()
            return side * a <= 1 if outside else abs(a) >= 1

        for k in range(remaining):
            q = (E * p).mid()
            if past(q):
                break
            p = q
        else:
            return
        remaining -= k + 1
        lo, hi = b(0), step
        for _ in range(4 * level + 8):
            m = (lo + hi) / 2
            q = ((A * m).exp() * p).mid()
            if past(q):
                hi = m
            else:
                lo = m
        t = (lo + hi) / 2
        q = c + (A * t).exp() * p
        states.append([side, *[X[a, 0].str(level + 10, radius=False) for a in (1, 2)]])
        times.append((k * step + t).str(level + 10, radius=False))
        regions.append(region)
        side = 1 if q[0, 0] > 0 else -1
        X = mat([[side], [q[1, 0].mid()], [q[2, 0].mid()]])
        if not outside:
            yield {
                "id": "section",
                "beta": str(beta),
                "inv": side * start,
                "regions": regions[:],
                "states": [v[:] for v in states],
                "t": times[:],
                "offsets": list(offsets),
            }


def find(K, beta, y, z, offsets=("0", "0", "0"), level=50, start=1):
    """All certified prefixes from one start. The empty list is inconclusive."""
    if start not in (-1, 1):
        raise ValueError("start must be +1 or -1")
    if K < 1 or level < 2:
        raise ValueError("positive K and level >= 2 required")
    dps = 100 + 4 * K + 2 * level
    result = []
    with ctx.workdps(dps):
        for row in estimates(K, str(beta), str(y), str(z), offsets, level, start):
            witnesses = []
            try:
                proof = patch(
                    row,
                    offsets,
                    qr=f"1e-{level // 2}",
                    radius=f"1e-{level}",
                    witness=witnesses,
                    precision=dps,
                )
            except (ArithmeticError, AssertionError, ValueError, ZeroDivisionError):
                continue
            if proof["full_period_x_maxima"] != K:
                continue
            # Replace preliminary open-trajectory estimates by enclosed starts.
            for i, (_, _, yz, _, _, t, _, _) in enumerate(witnesses):
                row["states"][i][1:] = [
                    v.mid().str(level + 5, radius=False) for v in yz
                ]
                row["t"][i] = t.mid().str(level + 5, radius=False)
            result.append({"root": row, "proof": proof})
    return result


def lattice(K, level, beta, offsets=("0", "0", "0"), bounds=((-103, 103), (-103, 103))):
    """One finite grid, streamed. Use local bounds in practice. May repeat roots."""
    from decimal import Decimal, localcontext

    with localcontext() as c:
        c.prec = level + 12
        c.Emax = max(c.Emax, level + 12)
        c.Emin = min(c.Emin, -level - 12)
        h = Decimal(1).scaleb(-level)

        def indices(pair):
            return range(
                int(Decimal(str(pair[0])) / h), int(Decimal(str(pair[1])) / h) + 1
            )

        # Do not materialize the full grid.
        for i in indices(bounds[0]):
            for j in indices(bounds[1]):
                for side in (-1, 1):
                    yield from find(
                        K, beta, str(i * h), str(j * h), offsets, level, side
                    )


def parameter_grid(K, level, box, **options):
    """Stream a single scale for a box of offsets da,dm0,dm1 and absolute beta.

    Exact integer/decimal bounds. Round the search domain outwards, including
    boundary roots. This exhaustive limit is very expensive even at low K.
    """
    import math
    from decimal import Decimal, localcontext
    from fractions import Fraction

    if len(box) != 4:
        raise ValueError("four pairs of decimal bounds required")

    def visit(centers):
        if len(centers) == 4:
            yield from lattice(K, level, centers[3], centers[:3], **options)
            return
        lo, hi = [Fraction(str(u)) * 10**level for u in box[len(centers)]]
        for j in range(math.floor(lo), math.ceil(hi) + 1):
            yield from visit(centers + [str(Decimal(j).scaleb(-level))])

    with localcontext() as c:
        c.prec = level + 12
        c.Emax = max(c.Emax, level + 12)
        c.Emin = min(c.Emin, -level - 12)
        yield from visit([])


def circuit_offsets(text):
    """Keep the supplied numbers exact when translating absolute settings."""
    try:
        alpha, inner, outer = map(Fraction, text.split(","))
    except (ValueError, ZeroDivisionError) as err:
        raise argparse.ArgumentTypeError("expected alpha,m0,m1 as decimals or fractions") from err
    if alpha <= 0 or outer == -1:
        raise argparse.ArgumentTypeError("this solver needs alpha > 0 and m1 != -1")
    return [str(alpha - 9), str(inner + Fraction(8, 7)), str(outer + Fraction(5, 7))]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("K", type=int)
    p.add_argument("beta")
    p.add_argument("y")
    p.add_argument("z")
    settings = p.add_mutually_exclusive_group()
    settings.add_argument("--offsets", nargs=3, default=["0"] * 3)
    settings.add_argument(
        "--circuit", dest="offsets", type=circuit_offsets, metavar="ALPHA,M0,M1",
        help="Absolute lossless settings, e.g. --circuit=9,-8/7,-5/7",
    )
    p.add_argument("--level", type=int, default=50)
    p.add_argument("--start", choices=(-1, 1), type=int, default=1)
    args = p.parse_args()
    roots = find(**vars(args))
    if not roots:
        raise SystemExit("unresolved start")
    print(json.dumps(roots, indent=2))
