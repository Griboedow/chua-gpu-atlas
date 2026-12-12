"""Certified finite partitions of Chua sinks at a specified clearance.

Run one attempt on the whole domain with --full, or a restricted audit on
a specified 8D tile. This is a reference algorithm. The full dyadic grid
has exponential cost. An incomplete sweep never certifies separation.
"""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import ceil, prod
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx
from flow import PARAMETERS, Q, field, shot


def number(x):
    return Q(str(Fraction(str(x))))


def domain(high):
    return (
        [(Q(-104), Q(104))] * 3
        + [(number(x), number(y)) for x, y in PARAMETERS]
        + [(Q(1, 8), 1 / high)]
    )


def norm(m):
    return max(
        sum(m[i, j].abs_upper() for j in range(m.ncols())).upper()
        for i in range(m.nrows())
    )


def assess(center, half, low, high, r, steps, rational=False):
    """One grid cell. Return an exclusion, an anchor axis, or None.

    Parameter boxes are clipped only when making the grid. A chart
    certificate extends past the faces. Its controller is then restricted
    to the physical parameter box, a convex operation.
    """
    if not (0 < low < high <= 1 and 0 < r <= Q(1, 16) and max(half) <= r * r / 32):
        raise ValueError("invalid test scales")
    F, D, stationary, margins = shot(center, half, steps, rational)
    if (
        any(not z.contains(0) for z in F.entries())
        or not stationary.contains(0)
        or any(t < b(high) for t in margins)
    ):
        return "excluded"
    # All genuine roots missed by the exclusions converge to strict
    # nonstationary sinks as h goes to zero and the oracle is refined.
    inner = r * r
    outer = [r] * 3 + [inner] * 4 + [r]
    if center[7] <= r:
        return None
    G = [b(v) + b(0, b(h)) for v, h in zip(center, outer)]
    f = field(G[:3], G[3:7])
    if not any(not x.contains(0) for x in f):
        return None
    _, J, _, bounds = shot(center, outer, steps, rational)
    if not all(v > b(low) for v in bounds):
        return None
    fixed = shot(center, [Q(0)] * 8, steps, rational)[0]
    for axis in range(3):
        if f[axis].contains(0):
            continue
        dep = [i for i in range(3) if i != axis] + [7]
        free = [axis, 3, 4, 5, 6]

        def columns(A, indices):
            return mat(3, len(indices), [A[i, j] for i in range(3) for j in indices])

        try:
            C = columns(D, dep).mid().inv().mid()
        except (ValueError, ZeroDivisionError):
            continue
        E = C * columns(J, dep)
        for i in range(3):
            E[i, i] -= 1
        if not (norm(E) < b(1) / 2):
            continue
        # The anchor, evaluated at the free center, is less than inner/8
        # from this center. The entire graph stays inside the outer box.
        correction = norm(C * fixed)
        if (
            correction < b(inner) / 16
            and correction + b(inner) * norm(C * columns(J, free)) < b(r) / 2
        ):
            return axis
    return None


def labels(keys):
    """Components under closed-cube adjacency, including diagonal contacts."""
    left = set(keys)
    out = {}
    for v in sorted(keys):
        if v not in left:
            continue
        left.remove(v)
        queue = [v]
        while queue:
            u = queue.pop()
            out[u] = v
            if len(left) < 3 ** len(u):
                ns = [w for w in left if all(abs(a - c) <= 1 for a, c in zip(u, w))]
            else:
                ns = [
                    w for w in product(*(range(i - 1, i + 2) for i in u)) if w in left
                ]
            left.difference_update(ns)
            queue.extend(ns)
    return out


def cells(size):
    """Stream arbitrary-size grids without materializing even one axis."""
    if not size:
        yield ()
        return
    for i in range(size[0]):
        for rest in cells(size[1:]):
            yield (i, *rest)


def attempt(low, high, level, steps, tile=None, rational=True, limit=None):
    if not (0 < low < high <= 1 and level >= 4 and steps >= 1):
        raise ValueError("need 0 < lower < upper <= 1, level >= 4 and steps >= 1")
    base = domain(high)
    box = base if tile is None else [(number(x), number(y)) for x, y in tile]
    if len(box) != 8 or not all(a <= c <= d <= g for (a, g), (c, d) in zip(base, box)):
        raise ValueError("invalid tile")
    r = Q(1, 2**level)
    h = r**3 / 16
    size = [max(1, int(ceil((y - x) / h))) for x, y in box]  # noqa: RUF046 - flint returns fmpz
    total = prod(size)
    result = {
        "scope": "full" if box == base else "tile",
        "low": str(low),
        "high": str(high),
        "bounds": [[str(x), str(y)] for x, y in box],
        "level": level,
        "steps": steps,
        "backend": "rational" if rational else "arb",
        "shape": size,
        "total": total,
    }
    if limit is not None and total > limit:
        return dict(**result, status="budget exceeded")
    active = {}
    with ctx.workprec(max(128, 12 * level + 80)):
        for n, key in enumerate(cells(size)):
            endpoints = [
                (x + i * h, min(y, x + (i + 1) * h)) for (x, y), i in zip(box, key)
            ]
            center = [(x + y) / 2 for x, y in endpoints]
            half = [(y - x) / 2 for x, y in endpoints]
            try:
                code = assess(center, half, low, high, r, steps, rational)
            except (ArithmeticError, ValueError, OverflowError):
                code = None
            if code is None:
                return dict(**result, status="unresolved", cell=key, visited=n + 1)
            if code != "excluded":
                active[key] = code
    representatives = labels(active)
    return dict(
        **result,
        status="covered",
        active=[
            {"cell": k, "axis": v, "group": representatives[k]}
            for k, v in active.items()
        ],
    )


def solve(low, high):
    """Unbudgeted exhaustion in principle. See the cost warning in README."""
    low, high = map(number, (low, high))
    j = 4
    while True:
        result = attempt(low, high, j, 2 ** (4 * j))
        if result["status"] == "covered":
            return result
        j += 1


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--low", default="1/16")
    p.add_argument("--high", default="1/8")
    p.add_argument("--level", type=int, default=5)
    p.add_argument("--steps", type=int, default=32)
    p.add_argument("--limit", type=int, default=10000)
    p.add_argument("--rational", action="store_true")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--full", action="store_true")
    g.add_argument(
        "--tile",
        type=Path,
        help="Eight rational intervals in x,y,z,alpha,beta,h0,h1,T order",
    )
    args = p.parse_args()
    result = attempt(
        number(args.low),
        number(args.high),
        args.level,
        args.steps,
        None if args.full else json.loads(args.tile.read_text()),
        args.rational,
        args.limit,
    )
    print(json.dumps(result, indent=2))
    if result["status"] != "covered":
        raise SystemExit(2)
