"""Verify lossless Chua knot diagrams by sorting real-mode strip endpoints."""

import argparse
import hashlib
import json
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import combinations, pairwise
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import regina
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
for folder in ("chua_separation", "chua_peak_knots", "chua_torus_windows"):
    sys.path.insert(0, str(ROOT / "research" / folder))
from alexander import evaluations
from jones3 import jones_coefficients
from verify_torus import modes
from words import cycle, expand, field

if not __debug__:
    raise RuntimeError("Enable assertions for orbit and diagram checks")


def sign(x):
    assert x < 0 or x > 0
    return 1 if x > 0 else -1


def vertical(edge, h, arc):
    # Counterclockwise traversal: bottom, right, top, left.
    return (2 - edge, h * edge, arc)


def horizontal(edge, x, arc):
    return (1 + edge, -x * edge, arc)


def boundary(points):
    order = sorted(points, key=lambda a: (a[0], a[1]))
    for p, q in pairwise(order):
        assert p[0] < q[0] or p[1] < q[1]
    result = [p[-1] for p in order]
    assert len(set(result)) == len(result) and set(result) == {-i for i in result}
    return result


def clock(flights, beta, phase):
    """Arc IDs follow the circuit. Positive endpoints start, negatives finish."""
    eigen = [modes(beta, outer) for outer in (False, True)]
    for pair in eigen:
        assert 0 < pair[1][0].imag < b.pi()
    strips, collars = defaultdict(list), defaultdict(list)
    directions = {}
    arc = 1
    for i, (region, A, c, X, t) in enumerate(flights):
        assert t > 0 and bool(region) == (i % 2 == 0)
        lam = eigen[int(bool(region))][0][0].real
        kappa = (lam**2 + lam + beta) / 9
        H = mat([[kappa, lam, 1]]) * X
        h = H[0, 0]
        d = sign(lam * h)
        sigma = region or flights[i - 1][0]
        tau = region or flights[(i + 1) % len(flights)][0]
        assert d == tau
        start = sigma if region else -sigma
        stop = -tau if region else tau
        assert (X + c)[0, 0].contains(sigma) and start * (A * X)[0, 0] > 0
        directions[arc] = start
        collars[sigma].append(vertical(start, h, -arc))
        arc += 1
        u = abs(h).log() / lam - phase
        j = int(u.floor().unique_fmpz())
        assert j < u < j + 1
        key = (region, d, j)
        strips[key].append(vertical(-start, h, arc))
        while u + t > j + 1:
            offset = j + 1 - u
            assert 0 < offset < t
            x = (((A * offset).exp() * X) + c)[0, 0]
            assert (region * x > 1) if region else (abs(x) < 1)
            strips[key].append(horizontal(d, x, -arc))
            j += 1
            arc += 1
            key = (region, d, j)
            strips[key].append(horizontal(-d, x, arc))
        assert j < u + t < j + 1
        h_end = h * (lam * t).exp()
        strips[key].append(vertical(stop, h_end, -arc))
        arc += 1
        collars[tau].append(vertical(-stop, h_end, arc if i + 1 < len(flights) else 1))
    cells = []
    for (region, d, j), points in sorted(strips.items()):
        cells.append([region, d, j, boundary(points)])
    for sigma, points in sorted(collars.items()):
        cells.append([sigma, 0, None, boundary(points)])
    return {"cells": cells, "collars": sorted(directions.items())}


def chords(order, direction, base):
    """Replace the disk by a convex polygon. Avoid triple intersections."""
    ids = sorted(i for i in order if i > 0)
    for salt in range(1, 200):
        position = {i: k * (len(order) + k + salt) for k, i in enumerate(order)}
        visits = {i: [] for i in ids}
        for a, b_ in combinations(ids, 2):
            u, v, w, z = [position[i] for i in (a, -a, b_, -b_)]
            f, g = (u - w) * (u - z), (v - w) * (v - z)
            if f * g > 0:
                continue
            h, k = (w - u) * (w - v), (z - u) * (z - v)
            assert f * g < 0 and h * k < 0
            handed = base * direction.get(a, 1) * direction.get(b_, 1)
            det = (v - u) * (z - w) * (w + z - u - v)
            first_over = sign(det) == handed
            visits[a].append((Fraction(f, f - g), (a, b_), first_over, handed))
            visits[b_].append((Fraction(h, h - k), (a, b_), not first_over, handed))
        if all(len({q[0] for q in row}) == len(row) for row in visits.values()):
            return visits
    raise ArithmeticError("Non-generic chords")


def planar_diagram(code):
    visits = {}
    direction = dict(code["collars"])
    for region, d, _, order in code["cells"]:
        v = chords(order, direction, -(d or region))
        assert not set(v).intersection(visits)
        assert all((i in direction) == (d == 0) for i in v)
        visits.update(v)
    assert sorted(visits) == list(range(1, len(visits) + 1))
    n = sum(len(row) for row in visits.values())
    assert n % 2 == 0
    pd = defaultdict(lambda: [None] * 4)
    j = 0
    for i in sorted(visits):
        for _, name, over, handed in sorted(visits[i]):
            row = pd[name]
            place = (3 if handed > 0 else 1) if over else 0
            row[place] = j
            j = (j + 1) % n
            row[(place + 2) % 4] = j
    assert len(pd) == n // 2 and all(None not in row for row in pd.values())
    return list(pd.values())


def invariants(pd):
    det, odd = evaluations(pd)
    if len(pd) < 2:
        return det, odd, 0
    diagram = regina.Link.fromPD([[i + 1 for i in row] for row in pd])
    assert diagram.isClassical() and diagram.countComponents() == 1
    _, third = jones_coefficients(diagram)
    return det, odd, third


def peak(row):
    ctx.dps = 190
    flights, cert = cycle(expand(row))
    assert cert["status"] == "passed"
    if row["inv"] == -1:
        flights += [(-r, A, -c, -X, t) for r, A, c, X, t in flights]
    return flights, b(row["beta"])


def cell_transfers(code):
    """Sort by the overpass relation within each strip or collar."""
    from graphlib import TopologicalSorter

    direction = dict(code["collars"])
    for region, d, _, order in code["cells"]:
        v = chords(order, direction, -(d or region))
        graph = {
            i: [sum(cross) - i for _, cross, over, _ in row if not over]
            for i, row in v.items()
        }
        yield [(i, sorted(v[i])) for i in TopologicalSorter(graph).static_order()]


def reduced_minor(code, t):
    """Eliminate arc colours except on the exit of each collar. Clear powers of 2."""
    from flint import fmpz_mat

    starts = [i for i, _ in code["collars"]]
    size = len(starts) - 1
    n = sum(len(o) // 2 for _, _, _, o in code["cells"])
    at = {}
    basis = {}
    for j, i in enumerate(starts):
        w = fmpz_mat(1, size)
        if j:
            w[0, j - 1] = 1
        basis[i + 1] = w
        at[i + 1] = (w, 0)
    for cell in cell_transfers(code):
        above = {}
        for i, path in cell:
            a, d = at.pop(i)
            for _, crossing, over, handed in path:
                if over:
                    above[crossing] = (a, d)
                    continue
                b_, e = above.pop(crossing)
                # U_out = t^handed U_in + (1 - t^handed) O.
                if t == -1:
                    a = 2 * b_ - a
                elif t == 2:
                    k = max(d, e)
                    A = a * (1 << (k - d))
                    B = b_ * (1 << (k - e))
                    if handed > 0:
                        a, d = 2 * A - B, k
                    else:
                        a, d = A + B, k + 1
                else:
                    raise ValueError(t)
            assert i % n + 1 not in at
            at[i % n + 1] = a, d
        assert not above
    assert at.keys() == basis.keys()
    rows = []
    for i, v in list(basis.items())[1:]:
        a, d = at[i]
        rows.extend((v * (1 << d) - a).entries())
    det = abs(int(fmpz_mat(size, size, rows).det()))
    assert det > 0
    return det if t == -1 else det // (det & -det)


def jones_sweep(pd):
    """Sum interleaved pairs in the two components at each descending flip."""
    if len(pd) < 2:
        return 0
    import numpy as np
    from jones3 import chords as gauss_chords

    n = len(pd)
    assert n < 10**7  # every vector entry and vector sum stays within int64
    knot = regina.Link.fromPD([[i + 1 for i in row] for row in pd])
    starts, ends, under, signs = zip(*gauss_chords(knot))
    end = np.array(ends, dtype=np.int64)
    stop = np.searchsorted(starts, end)
    U = np.array(under)
    s = np.array(signs, dtype=np.int64)
    twice_link = np.zeros(n, dtype=np.int64)
    future = [0] * (n + 1)
    parts = [0] * n
    pairs = np.zeros(n, dtype=np.int64)
    for i in reversed(range(n)):
        if under[i]:
            # Both chords later. They are either strictly inside or after i.
            parts[i] = int(pairs[end < ends[i]].sum()) + future[stop[i]]
        j = slice(i + 1, stop[i])
        cross = end[j] > ends[i]
        twice_link[i] += s[j][cross].sum()
        twice_link[j] += (-signs[i] if under[i] else signs[i]) * cross
        add = (cross & (U[j] != under[i])) * s[j] * signs[i]
        pairs[j] += add
        future[i] = future[i + 1] + int(add.sum())
    pairs.fill(0)
    assert future[0] % 2 == 0
    quadratic = -3 * (future[0] // 2)
    cubic = 0
    for i, t in enumerate(signs):
        if under[i]:
            # The outside component may also have one earlier and one later
            # chord. Earlier chords are all over-first after descending flips.
            parts[i] += int(pairs[stop[i] :].sum())
            assert parts[i] % 2 == 0 and twice_link[i] % 2 == 0
            link = int(twice_link[i]) // 2
            after = quadratic + 3 * link * t
            cubic += t * (quadratic + after + 3 * parts[i] - 3 * link * link)
            quadratic = after
        j = slice(i + 1, stop[i])
        pairs[j] += ((end[j] > ends[i]) & U[j]) * s[j] * (-t if under[i] else t)
    assert quadratic == 0
    return cubic


def result(flights, beta):
    code = clock(flights, beta, b(1) / 3)
    pd = planar_diagram(code)
    values = reduced_minor(code, -1), reduced_minor(code, 2), jones_sweep(pd)
    if len(pd) <= 150:
        assert values == invariants(pd)
    det, odd, third = values
    return {
        "flights": len(flights),
        "pieces": sum(len(o) // 2 for _, _, _, o in code["cells"]),
        "crossings": len(pd),
        "determinant": det,
        "alexander_2_odd": str(odd),
        "jones_3": third,
        "code_sha256": hashlib.sha256(json.dumps(code).encode()).hexdigest(),
    }


def check(row):
    record = result(*peak(row))
    label = "K" + str(row["K"])
    stored = ROOT / "results/chua-peak-knots"
    classes = json.loads((stored / "classes.json").read_text())["classes"]
    (target,) = [c for c in classes if label in c["ids"]]
    diagrams = json.loads((stored / "diagrams.json").read_text())
    for key in ["alexander_2_odd", "jones_3"]:
        assert record[key] == target[key], (label, key, record[key], target[key])
    if label in diagrams:
        assert record["determinant"] == diagrams[label]["determinant"]
    if row["inv"] == -1:
        from math import isqrt

        for key in ["determinant", "alexander_2_odd"]:
            z = int(record[key])
            assert isqrt(z) ** 2 == z
        assert record["jones_3"] == 0
    return label, record


def torus35(directory):
    sys.path.insert(0, str(ROOT / "research/chua_torus_diagrams"))
    from section_braids import enclosed, orbit_path

    ctx.dps = 110
    X = enclosed(json.loads(orbit_path(directory, 35).read_text()))
    flights = []
    for i in range(8 * 35):
        side = (-1) ** (i // 4)
        r = 0 if i % 2 else side
        A, c = field(X[-1], r)
        m = mat([[side], [X[3 * i]], [X[3 * i + 1]]]) - c
        flights.append((r, A, c, m, X[3 * i + 2]))
    record = result(flights, X[-1])
    p, q = 17, -35
    assert record["determinant"] == 1
    assert int(record["alexander_2_odd"]) == (2 ** (-p * q) - 1) // (
        (2**p - 1) * (2 ** (-q) - 1)
    )
    assert record["jones_3"] == -p * q * (p**2 - 1) * (q**2 - 1) // 24
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--peak", type=int)
    parser.add_argument("--orbits", type=Path)
    args = parser.parse_args()
    rows = (ROOT / "results/chua-peak-search/peaks.jsonl").read_text().splitlines()
    data = list(map(json.loads, rows))
    if args.peak is not None:
        (row,) = [r for r in data if r["K"] == args.peak]
        print(json.dumps(clock(*peak(row), b(1) / 3), indent=2))
    elif args.orbits:
        print(json.dumps(torus35(args.orbits), indent=2))
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            records = dict(pool.map(check, reversed(data)))
        print(json.dumps(dict(reversed(records.items())), indent=2))


if __name__ == "__main__":
    main()
