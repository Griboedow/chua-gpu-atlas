"""Enclose complete stability windows with a flight duration as coordinate.

The examples follow the signed half return of E09. Neither a monotone trace
nor prescribed endpoint types are required. See results/chua-global-width.
"""

import argparse
import itertools
import json

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from accuracy import upper
from branch_path import modes
from contrast import coordinate_box, vector, weighted
from flight_bounds import verify_flights
from validate import equations, identity, shifted


def maxabs(x):
    return max(a.abs_upper() for a in x.entries())


def radii(E, rhs, scale=None):
    """If |rhs|+|E|r < r, I-E is invertible and its solution belongs to (-r,r)."""
    if scale is None:
        scale = [b("1e-50")] * len(rhs)
    r = [(abs(z) * b("1.2") + v).upper() for z, v in zip(rhs, scale)]
    for _ in range(24):
        d = (E * vector([b(0, a) for a in r])).entries()
        m = [(x.abs_upper() + y.abs_upper()).upper() for x, y in zip(rhs, d)]
        ratio = max((x / a).upper() for a, x in zip(r, m))
        if ratio < 1:
            return r, ratio
        r = [max(a, (x * b("1.15")).upper()) for x, a in zip(m, r)]
        if max(r) > b("1e20"):
            break
    raise ArithmeticError("inclusion failed")


class FlightChart:
    def __init__(
        self,
        a,
        word=(1, -1, -1, -1, -1),
        s=-1,
        k=17,
        direction=("0.015", "0.0015", "0"),
    ):
        self.a = a
        self.word = word
        self.s = s
        self.k = k
        self.d = list(map(b, direction))
        self.n = len(word) * 6
        self.unit = vector([0] * self.n + [1])
        self.I = identity(self.n + 1)
        self.field = shifted([a * p for p in self.d])

    def modal(self, X, T, w=None, mark=1, *, parameter=False):
        """Real and complex modes propagated in their contracting directions.

        J has closure sign s*mark in columns 0 and 1 at the seam.
        When w is supplied, also return d(J[:n,:n])/dX [w].
        """
        n = self.n
        roots = [modes(self.a, X[-1], self.d, outer) for outer in (False, True)]
        F = mat(n + 1, 1)
        J = mat(n + 1, n + 1)
        U = mat(n + 1, n + 1) if w is not None else None
        if parameter:
            assert w is None
            U = mat(n + 1, 1)
        for i in range(n // 3):
            k = 3 * i
            j = (k + 3) % n
            c, pair = roots[(i + 1) % 2]
            side = self.word[i // 2]
            c = c * side
            t = X[k + 2]
            for ix, (r, e, l, q, part) in enumerate(pair):
                h, g = (k, j) if e == 1 else (j, k)
                sh = self.s if h == 0 and j == 0 else 1
                sg = self.s if g == 0 and j == 0 else 1
                mh = sh * mark if h == 0 and j == 0 else 1
                mg = sg * mark if g == 0 and j == 0 else 1
                x = sh * (self.word[h // 6] + l * X[h] + q * X[h + 1]) + c * (q - 1)
                y = sg * (self.word[g // 6] + l * X[g] + q * X[g + 1]) + c * (q - 1)
                R = e * r
                E = (R * t).exp()
                f = E * x - y
                db, dl, dq, _ = part[1]
                dx = sh * (dl * X[h] + dq * X[h + 1]) + c * dq
                dy = sg * (dl * X[g] + dq * X[g + 1]) + c * dq
                row = {
                    h: mh * E * l,
                    h + 1: mh * E * q,
                    g: -mg * l,
                    g + 1: -mg * q,
                    k + 2: E * R * x,
                    n: E * (dx + e * db * t * x) - dy,
                }
                if parameter:
                    ra, la, qa, ca = part[0]
                    const = c * qa + side * ca * (q - 1)
                    xa = sh * (la * X[h] + qa * X[h + 1]) + const
                    ya = sg * (la * X[g] + qa * X[g + 1]) + const
                    fa = E * (xa + e * ra * t * x) - ya
                if w is not None:
                    wb = w[-1]
                    dz = sh * (l * w[h] + q * w[h + 1]) + dx * wb
                    de = R * w[k + 2] + e * db * t * wb
                    deriv = {
                        h: mh * E * (de * l + dl * wb),
                        h + 1: mh * E * (de * q + dq * wb),
                        g: -mg * dl * wb,
                        g + 1: -mg * dq * wb,
                        k + 2: E * ((R * de + e * db * wb) * x + R * dz),
                    }
                for offset, key in enumerate(["real", "imag"] if ix else ["real"]):
                    u = k + ix + offset
                    F[u, 0] = getattr(f, key)
                    if parameter:
                        U[u, 0] = getattr(fa, key)
                    for col, val in row.items():
                        J[u, col] = getattr(val, key)
                    if w is not None:
                        for col, val in deriv.items():
                            U[u, col] = getattr(val, key)
        F[n, 0] = X[self.k] - T
        J[n, self.k] = 1
        return F, J, U

    def refine(self, seed, T):
        X = [b(v).mid() for v in seed]
        for _ in range(10):
            F, J, _ = self.modal(X, T)
            C = J.mid().inv().mid()
            if maxabs(C * F) < b("1e-42"):
                return X, F, J, C
            X = [x.mid() for x in (vector(X) - C * F).entries()]
        raise ArithmeticError("Newton")

    def graph(self, seed, T, h):
        x, F, _J, C = self.refine(seed, T)
        c = (C * self.unit).mid()
        r0 = [(abs(t) * h + b("1e-38")).upper() for t in c.entries()]
        for _ in range(8):
            X = coordinate_box(x, r0)
            _, H, _ = self.modal(X, T)
            E = self.I - C * H
            err = C * self.unit - C * (H * c)
            rhs = (C * F + err * b(0, h)).entries()
            r, _ = radii(E, rhs)
            test = [(abs(t) * h + d).upper() for t, d in zip(c.entries(), r)]
            if all(p < q for p, q in zip(test, r0)):
                break
            r0 = [(max(p, q) * b("1.08")).upper() for p, q in zip(test, r0)]
        else:
            raise ArithmeticError("tube")
        R, _eta = radii(E, err.entries())
        V = coordinate_box(c.entries(), R)
        Q = weighted(E * vector([b(0, g) for g in r]), r)
        assert Q < 1
        return x, X, V, Q

    def audit(self, X):
        cnt = verify_flights(
            X[:-1] + [self.a], X[-1], self.word, self.s, self.d, details=True
        )
        a0 = 9 + self.d[0] * self.a
        m0 = -b(8) / 7 + self.d[1] * self.a
        m1 = -b(5) / 7 + self.d[2] * self.a
        L = sum(
            (-1 - a0 * (1 + (m0 if i % 2 else m1))) * t for i, t in enumerate(X[2:-1:3])
        )
        assert L < -5
        return cnt

    def event(self, x, X, V, m):
        """Detect a +/-1 return multiplier through a bordered linear solve.

        The border column is frozen for the cell, so only A_m varies.
        The last component vanishes iff the variation equations are singular.
        """
        _, B, _ = self.modal(x, b(0), mark=m)
        _, H, R = self.modal(X, b(0), w=V, mark=m)
        for i in range(self.n):
            H[i, self.n] = B[i, self.n].mid()
        C = B.mid().inv().mid()
        E = self.I - C * H
        v = (C * self.unit).mid()
        r, _ = radii(E, (C * (self.unit - H * v)).entries())
        W = coordinate_box(v.entries(), r)
        if not W[-1].contains(0):
            return False
        # The scalar residual may vanish. Require strict monotonicity.
        Dx = -R * vector(W)
        cv = (C * Dx).mid()
        d, _ = radii(E, (C * (Dx - H * cv)).entries())
        if (cv[self.n, 0] + b(0, d[-1])).contains(0):
            raise ArithmeticError("stationary")
        return True

    def endpoint(self, p, m):
        f, J, d = equations(p, self.word, b(m), self.s, field_fn=self.field)
        return f, J, d

    def enclose(self, p, T=None, m=None):
        def calc(u):
            return self.endpoint(u, m) if m is not None else self.modal(u, T)

        p = [v.mid() for v in p]
        for _ in range(10):
            F, J, _ = calc(p)
            C = J.mid().inv().mid()
            if maxabs(C * F) < b("1e-42"):
                break
            p = [z.mid() for z in (vector(p) - C * F).entries()]
        else:
            raise ArithmeticError("endpoint Newton")
        h = b("1e-38")
        X = coordinate_box(p, [h] * len(p))
        _, H, _ = calc(X)
        d = (self.I - C * H) * vector([b(0, h)] * len(p))
        if not maxabs(C * F + d) < h:
            raise ArithmeticError("endpoint contraction")
        return X

    def cell(self, p, l, r):
        T = (l + r) / 2
        x, X, V, rho = self.graph(p, T, (r - l) / 2)
        cnt = self.audit(X)
        possible = [m for m in (-1, 1) if self.event(x, X, V, m)]
        if len(possible) > 1:
            raise ArithmeticError("two possible events")
        pair = [self.enclose(x, T=a) for a in (l, r)]

        def inside_enclosure(P):
            return all(bx.contains_interior(pt) for bx, pt in zip(X, P))

        assert all(inside_enclosure(P) for P in pair)
        edge = None
        if possible:
            m = possible[0]
            vals = [self.endpoint(P, m)[0][self.n, 0] for P in pair]
            assert all(not u.contains(0) for u in vals)
            if vals[0] * vals[1] < 0:
                edge = m
        return x, X, pair, edge, rho, cnt, V[-1]


# A single rounded orbit near the middle of the tests, used as Newton input.
SEED = [
    0.21013,
    -0.16489,
    1.31839,
    -0.38267,
    -1.57589,
    1.90050,
    -0.11550,
    0.43807,
    1.49829,
    0.26712,
    1.11789,
    0.58841,
    -0.09128,
    0.10817,
    1.42762,
    0.37739,
    1.55139,
    3.03984,
    -0.10621,
    0.59532,
    1.68485,
    0.15744,
    0.68488,
    0.06282,
    0.12466,
    0.55645,
    1.7468,
    0.31483,
    1.30351,
    0.87854,
    14.4427,
]


# Values of a and flight duration T along each polygonal path.
ROUTES = [
    [
        ("0", "3.03546"),
        (".70", "3.04"),
        (".724", "3.04"),
        (".75", "3.04"),
        ("1", "3.04"),
    ],
    [(".70", "3.004"), (".75", "3.000"), ("1", "2.979")],
    [(".70", "3.075"), (".724", "3.076"), (".75", "3.079"), ("1", "3.107")],
]


def seed(pair):
    a, t = pair
    ch = FlightChart(a)
    x = ch.refine(SEED, b("3.04"))[0]
    if abs(t - b("3.04")) > b(".06"):
        x = ch.refine(x, (t + b("3.04")) / 2)[0]
    y = ch.enclose(x, T=t)
    for m in (-1, 1):
        assert m * ch.endpoint(y, m)[0][ch.n, 0] < 0
    return y


def anchors(a, ch, cells, events):
    nodes = sorted({T for route in ROUTES for v, T in route if float(v) == float(a)})
    if a == "0.70":
        nodes.extend(["3.020", "3.060"])
    out = []
    for t in sorted(nodes):
        T = b(t)
        x = seed((ch.a, T))
        assert any(
            l < T < r and all(y.contains_interior(z) for y, z in zip(c[1], x))
            for l, r, c in cells
        )
        i = next(
            i
            for i, ((_, u), (_, v)) in enumerate(zip(events[::2], events[1::2]))
            if u[ch.k] < T < v[ch.k]
        )
        f, _, d = ch.endpoint(x, 1)
        q = 1 + f[ch.n, 0] / (1 + ch.s * d)
        out.append({"T": t, "window": i + 1, "beta": x[-1].str(21), "q": q.str(12)})
    assert {r["window"] for r in out} == set(range(1, len(events) // 2 + 1))
    return out


def coverage(windows):
    """Sweep strictly separated endpoint boxes in beta."""
    cuts = sorted((x, sign) for lo, hi in windows for x, sign in [(lo, 1), (hi, -1)])
    total = sum((hi - lo for lo, hi in windows), b(0))
    counts = [b(0)] * len(windows)
    n = 0
    for (x, sign), (y, _) in itertools.pairwise(cuts):
        if not x < y:
            raise ArithmeticError("unresolved endpoint order")
        n += sign
        if n > 0:
            counts[n - 1] += y - x
    assert total.overlaps(sum(((i + 1) * v for i, v in enumerate(counts)), b(0)))
    return {
        "sum_width": total.str(20),
        "union": sum(counts, b(0)).str(20),
        "at_least_two": sum(counts[1:], b(0)).str(20),
    }


def interior(cells, hits):
    """Enclose widths using orbits inside each window and tangent bounds."""
    result = []
    for i, j in zip(hits[::2], hits[1::2]):
        assert i + 1 < j
        lower = abs(cells[i][2][2][1][-1] - cells[j][2][2][0][-1])
        tails = sum((cells[k][1] - cells[k][0]) * abs(cells[k][2][-1]) for k in (i, j))
        upper = (lower + tails).upper()
        assert lower > 0
        result.append((lower.lower(), upper))
    return result


def arc(a, start, stop, *, interior_only=False):
    ch = FlightChart(b(a))
    t0 = b("3.0400001")
    x = ch.refine(SEED, t0)[0]
    cells = []

    def walk(left, right, seed, depth=0):
        l, r = sorted((left, right))
        try:
            q = ch.cell(seed, l, r)
            if q[3] and r - l > b("0.000002"):
                raise ArithmeticError("subdivide edge cell")
            cells.append((l, r, q))
            return q[2][int(left < right)]
        except (ValueError, AssertionError, ArithmeticError, ZeroDivisionError):
            if depth >= 15:
                print(a, left, right, seed[-1], flush=True)
                raise
            mid = (left + right) / 2
            y = walk(left, mid, seed, depth + 1)
            return walk(mid, right, y, depth + 1)

    for target in [start, stop]:
        y = x
        t = t0
        count = int(abs(float(b(target) - t0)) / 0.00065) + 1
        for i in range(count):
            u = t0 + (b(target) - t0) * (i + 1) / count
            y = walk(t, u, y)
            t = u
        if target == start:
            cells.reverse()
    prev = None
    events = []
    rhos = []
    counts = set()
    hits = []
    for i, (l, r, (x, X, pair, edge, rho, cnt, d_beta)) in enumerate(cells):
        if prev is not None:
            assert prev[0].overlaps(l)
            assert all(bx.contains_interior(pt) for bx, pt in zip(X, prev[1]))
        prev = (r, pair[1])
        if edge:
            hits.append(i)
        counts.add((cnt["peaks"], cnt["returns"]))
        rhos.append(rho)
    assert len(counts) == 1
    assert len(hits) % 2 == 0 and hits
    q = []
    for u in [cells[0][2][2][0], cells[-1][2][2][1]]:
        assert any(m * ch.endpoint(u, m)[0][ch.n, 0] > 0 for m in (-1, 1))
    for i, j in itertools.pairwise(hits):
        assert i + 1 < j
        p = cells[i][2][2][1]
        f, _, d = ch.endpoint(p, 1)
        val = 1 + f[ch.n, 0] / (1 + ch.s * d)
        assert abs(val) < 1 if len(q) % 2 == 0 else abs(val) > 1
        q.append(val)
    bounds = interior(cells, hits)
    estimate = [
        {"lower": lo.lower().str(20), "upper": hi.upper().str(20)} for lo, hi in bounds
    ]
    if interior_only:
        return {"a": a, "intervals": estimate}
    for i in hits:
        l, r, (x, X, _, m, *_) = cells[i]
        z = ch.enclose(x, m=m)
        assert l < z[ch.k] < r and all(y.contains_interior(w) for y, w in zip(X, z))
        events.append((m, z))
    for j in range(len(events) - 1):
        m, lo = events[j]
        n, hi = events[j + 1]
        assert lo[ch.k] < hi[ch.k]
        T = ((lo[ch.k] + hi[ch.k]) / 2).mid()
        cell = next(z for z in cells if z[0] < T < z[1])
        p = ch.enclose(cell[2][0], T=T)
        assert all(bx.contains_interior(pt) for bx, pt in zip(cell[2][1], p))
        f, _J, d = ch.endpoint(p, 1)
        val = 1 + f[ch.n, 0] / (1 + ch.s * d)
        assert abs(val) < 1 if j % 2 == 0 else abs(val) > 1
        q[j] = val
    rows = []
    windows = []
    for (m, left), (n, right) in zip(events[::2], events[1::2]):
        l, h = sorted([left[-1], right[-1]])
        assert h > l
        lo, hi = bounds[len(rows)]
        assert lo < h - l < hi
        windows.append((l, h))
        rows.append(
            {
                "interior": estimate[len(rows)],
                "start": left[ch.k].str(23),
                "end": right[ch.k].str(23),
                "endpoints": [m, n],
                "lower": l.str(24),
                "upper": h.str(24),
                "width": (h - l).str(20),
            }
        )
    linked = anchors(a, ch, cells, events)
    return {
        "a": a,
        "anchors": linked,
        "T": [start, stop],
        "cells": len(cells),
        "rho": upper(max(rhos)),
        "peaks": cnt["peaks"],
        "returns": cnt["returns"],
        "markers": [x.str(12) for x in q],
        "windows": rows,
        "coverage": coverage(windows),
    }


CASES = [
    ("0.70", "2.999", "3.081"),
    ("0.724", "2.997", "3.084"),
    ("0.75", "2.994", "3.087"),
    ("1", "2.975", "3.110"),
]


def run(case, interior_only=False):
    with ctx.workdps(65):
        return arc(*case, interior_only=interior_only)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    from concurrent.futures import ProcessPoolExecutor

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--case", choices=[s[0] for s in CASES])
    parser.add_argument(
        "--interior-only", action="store_true", help="skip all neutral endpoint solves"
    )
    args = parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        cases = [x for x in CASES if args.case is None or x[0] == args.case]
        out = list(pool.map(run, cases, [args.interior_only] * len(cases)))
    print(json.dumps(out, indent=2))
