"""Interval PD codes directly from the Chua flow, in a (y,z) projection.

All components use common parameters and are oriented by increasing time.
A failed bound is inconclusive. Use a single row to obtain a knot.
"""

import sys
from fractions import Fraction
from functools import cached_property
from itertools import combinations, pairwise
from math import factorial
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import arb_poly, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from enclose import certify, norm, propagate


def number(s):
    f = (
        sum(map(Fraction, str(s).split("+")))
        if "/" in str(s) and "+" in str(s)
        else Fraction(str(s))
    )
    return b(f.numerator) / f.denominator


class Circuit:
    def __init__(self, alpha="9", m0="-8/7", m1="-5/7", gamma="0"):
        self.alpha, self.m0, self.m1 = map(number, (alpha, m0, m1))
        assert number(gamma) == 0 and self.alpha > 0
        self.H = b(0, abs(1 + self.m0).max(abs(1 + self.m1)).upper())

    def view(self, beta, tilt):
        # Z=z+tilt*y, Y=-Z'/beta. The new field has Z'=-beta Y.
        # J bounds secant matrices between any two points, even across seams.
        t = number(tilt)
        self.B = mat([[1, 0, 0], [-t / beta, 1 + t / beta, -t / beta], [0, t, 1]])
        assert self.B.det() > 0
        self.C = self.B.inv()
        self.J = (
            self.B
            * mat([[-self.alpha * self.H, self.alpha, 0], [1, -1, 1], [0, -beta, 0]])
            * self.C
        )
        assert self.J[1, 0] > 0

    def field(self, beta, r):
        assert beta > 0
        a, m0, m1 = self.alpha, self.m0, self.m1
        k = r * (m1 - m0) / (1 + m1)
        return mat(
            [[-a * (1 + (m1 if r else m0)), a, 0], [1, -1, 1], [0, -beta, 0]]
        ), mat([[k], [0], [-k]])


def enclosures(row, circuit, qr, br):
    regs = row["regions"]
    assert row["inv"] in (-1, 1)
    assert len(regs) == len(row["states"]) == len(row["t"]) and not any(regs[1::2])
    entry = {"code": regs[::2], "symmetric": row["inv"] == -1}
    root = {
        "beta": str(row["beta"]),
        "times": row["t"],
        "starts_yz": [p[1:] for p in row["states"]],
    }
    witness = []
    proof = certify(entry, root, qr=qr, br=br, field_fn=circuit.field, witness=witness)
    assert proof["status"] == "passed"
    c = circuit
    witness = [
        (c.B * A * c.C, c.B * eq, p, x, y, t, r, s)
        for A, eq, p, x, y, t, r, s in witness
    ]
    return witness, proof


class Flow:
    def __init__(self, component, index, data, sign, circuit):
        A, c, p, x, _, t, _, _ = data
        self.ident = component, index
        self.A, self.c, self.t = A, sign * c, t
        self.v = sign * circuit.B * mat([[x], [p[0]], [p[1]]]) - self.c
        self.beta = -A[2, 1]

    def at(self, t):
        return (propagate(self.A, self.v, t) + self.c).entries()


class Cell:
    def __init__(self, flow, lo, hi):
        self.f, self.lo, self.hi = flow, lo, hi
        self.t = lo.union(hi)
        p = propagate(flow.A, flow.v, self.t)
        self.v = (flow.A * p).entries()
        self.p = (p + flow.c).entries()
        self.ends = [flow.at(lo), flow.at(hi)]
        for i in [1, 2]:
            if 0 not in self.v[i]:
                self.p[i] = self.ends[0][i].union(self.ends[1][i])
        self.children = None

    def split(self):
        if self.children is None:
            m = (self.lo + self.hi) / 2
            assert self.lo < m < self.hi, "insufficient flight precision"
            self.children = [Cell(self.f, self.lo, m), Cell(self.f, m, self.hi)]
        return self.children

    def bounds(self, i):
        k = int(self.v[i] < 0)
        return self.ends[k][i], self.ends[1 - k][i]

    @cached_property
    def series(self):
        # Taylor polynomials on a neighbourhood of this cell. A uniform
        # vector bound on all omitted terms is added to each coefficient
        # of degree zero. The guard in at() verifies the radius of use.
        r = (self.f.A * self.t.mid()).exp() * self.f.v
        coeffs = [(r + self.f.c).entries()]
        n = 27
        z = norm(self.f.A) / 16
        error = b(0, norm(r) * z.exp() * z**n / factorial(n))
        for j in range(1, n):
            r = self.f.A * r / b(j)
            coeffs.append(r.entries())
        return [arb_poly([head + error, *tail]) for head, *tail in zip(*coeffs)]

    def at(self, t, i):
        dt = t - self.t.mid()
        assert abs(dt) < b(1) / 16
        return self.series[i](dt)

    def inverse(self, i, s):
        # The target belongs to the exact monotone range. Contract an
        # enclosure of its unique inverse by the mean value theorem.
        t = self.t
        v = self.v[i]
        for _ in range(12):
            m = t.mid()
            t = t.intersection(m - (self.at(m, i) - s) / v)
            if t.rad() < b("1e-22"):
                break
            v = (
                -self.f.beta * self.at(t, 1)
                if i == 2
                else sum(
                    self.f.A[1, k] * (self.at(t, k) - self.f.c[k, 0]) for k in range(3)
                )
            )
            if 0 in v:
                v = (self.f.A * propagate(self.f.A, self.f.v, t))[i, 0]
            assert 0 not in v
        return t, self.at(t, 3 - i)


def angular_bound(c, a, d, i):
    # For D=(delta x, delta other) parametrised by s=i, D'=M D.
    # H encloses every secant slope of h(x)=x+g(x).
    J, beta = c.J, a.f.beta
    if i == 1:
        v, u = a.v[1], d.v[1]
        m11 = J[0, 0] / v - d.v[0] * J[1, 0] / (v * u)
        m12 = J[0, 2] / v - d.v[0] * J[1, 2] / (v * u)
        m21 = beta * a.p[1] * J[1, 0] / (v * u)
        m22 = beta * a.p[1] * J[1, 2] / (v * u)
    else:
        v, u = a.p[1], d.p[1]
        m11 = -J[0, 0] / (beta * v)
        m12 = (d.v[0] - J[0, 1] * u) / (beta * v * u)
        m21 = -J[1, 0] / (beta * v)
        m22 = (d.v[1] - J[1, 1] * u) / (beta * v * u)
    return abs(m21).max(abs(m12)) + abs(m22 - m11) / 2


class Crossing:
    def __init__(self, a, d, i, L, R):
        self.a, self.d, self.i = a, d, i
        self.L, self.R = L, R
        y = (L[0] + R[0]) / 2 if i == 1 else a.p[1]
        # At w=0 with w=delta other, w'=M21*delta x.
        assert 0 not in y
        m21_positive = y < 0 if i == 2 else (y > 0) == ((a.v[1] > 0) == (d.v[1] > 0))
        self.over = (R[1] > 0) == m21_positive
        self.flip = y < 0

    def refine(self):
        m = (self.L[0] + self.R[0]) / 2
        p = residual(self.a, self.d, self.i, m)
        if p[1] * self.L[1] > 0:
            self.L = p
        else:
            assert p[1] * self.R[1] > 0
            self.R = p

    def events(self):
        return [
            (cell.f.ident, self.L[j].union(self.R[j]))
            for j, cell in enumerate((self.a, self.d), 2)
        ]


def residual(a, d, i, s):
    t, p = a.inverse(i, s)
    u, q = d.inverse(i, s)
    assert 0 not in p - q, "crossing at a boundary or unresolved near tangency"
    return s, p - q, t, u


def compare(c, a, d, events, depth=0):
    if any(not a.p[i].overlaps(d.p[i]) for i in (1, 2)):
        return
    assert depth < 60, "unresolved projection"
    options = []
    for i in (1, 2):
        if 0 in a.v[i] or 0 in d.v[i]:
            continue
        x, y = a.bounds(i)
        u, v = d.bounds(i)
        L, R = x.max(u), y.min(v)
        if L > R:
            return
        if not L < R:
            continue
        rho = angular_bound(c, a, d, i) * (R - L)
        if rho < 3:
            options.append((float(rho), i, L, R))
    if not options:
        if a.t.rad() > d.t.rad():
            a, d = d, a
        for e in d.split():
            compare(c, a, e, events, depth + 1)
        return
    _, i, L, R = min(options)
    grid = [L, R]
    if i == 1 and not (L > 0 or R < 0):
        assert L < 0 < R, "zero at endpoint"
        grid.insert(1, b(0))
    p = residual(a, d, i, L)
    for s in grid[1:]:
        q = residual(a, d, i, s)
        if (p[1] > 0) != (q[1] > 0):
            events.append(Crossing(a, d, i, p, q))
        p = q


def collect(c, flights):
    groups = []
    hits = []
    for component, (row, witness) in enumerate(flights):
        cells = []
        for sign in [1, -1] if row["inv"] == -1 else [1]:
            for k, arc in enumerate(witness):
                f = Flow(component, k + (sign < 0) * len(witness), arc, sign, c)
                if arc[6]:
                    hits.append((sign * arc[3], sign * arc[2][0], sign * arc[2][1]))
                todo = [Cell(f, b(0), f.t)]
                while todo:
                    a = todo.pop()
                    if a.t.rad() < b("0.035") and any(0 not in a.v[i] for i in (1, 2)):
                        cells.append(a)
                    else:
                        assert a.t.rad() > b("1e-15"), "singular projection"
                        todo.extend(reversed(a.split()))
        groups.append(cells)
    for (r, y, z), (s, u, v) in combinations(hits, 2):
        assert r != s or not y.overlaps(u) or not z.overlaps(v), (
            "duplicate orbit or unresolved sections"
        )
    events = []
    cells = []
    for g in groups:
        for i, a in enumerate(g):
            a.index, a.group_size = i, len(g)
            cells.append(a)
    for a, d in combinations(cells, 2):
        if not a.p[1].overlaps(d.p[1]) or not a.p[2].overlaps(d.p[2]):
            continue
        if a.f.ident[0] == d.f.ident[0] and abs(a.index - d.index) in (
            1,
            a.group_size - 1,
        ):
            assert any(a.v[i] * d.v[i] > 0 for i in (1, 2)), "nonmonotone seam"
        else:
            compare(c, a, d, events)
    for _ in range(65):
        seq = sorted(
            [
                (arc, t.mid().fmpq(), t, k)
                for k, e in enumerate(events)
                for arc, t in e.events()
            ],
            key=lambda p: p[:2],
        )
        bad = set()
        for (arc, _, t, k), (arc2, _, u, l) in pairwise(seq):
            if arc == arc2 and not t < u:
                bad.update((k, l))
        if not bad:
            return events
        for k in bad:
            events[k].refine()
    raise ValueError("unresolved crossing order or triple point")


def diagram(events, components):
    seq = [[] for _ in components]
    pairs = []
    for e in events:
        (a, t), (d, u) = e.events()
        if a[0] not in components or d[0] not in components:
            continue
        i, j = 2 * len(pairs), 2 * len(pairs) + 1
        seq[components.index(a[0])].append((a[1], t.mid().fmpq(), i))
        seq[components.index(d[0])].append((d[1], u.mid().fmpq(), j))
        pairs.append((j, i, e.flip) if e.over else (i, j, e.flip))
    labels, prev = {}, {}
    for comp in seq:
        v = sorted(comp)
        for k, (_, _, i) in enumerate(v):
            labels[i] = len(labels) + 1
            prev[i] = v[k - 1][2]
    pd = [
        [
            labels[prev[u]],
            labels[v if flip else prev[v]],
            labels[u],
            labels[prev[v] if flip else v],
        ]
        for u, v, flip in pairs
    ]
    return {"pd": pd, "free_circles": seq.count([]), "visits": list(map(len, seq))}


def project(rows, params=None, *, tilt=0, qr="1e-40", br="1e-56"):
    """Rows as in predicted.json. Return diagram with 1-based PD labels."""
    with ctx.workdps(90):
        assert rows and len({str(r["beta"]) for r in rows}) == 1
        if params is None:
            params = rows[0].get("params", {})
            assert all(row.get("params", {}) == params for row in rows), (
                "different circuits"
            )
        c = Circuit(**params) if isinstance(params, dict) else Circuit(*params)
        c.view(b(str(rows[0]["beta"]), br), tilt)
        witnesses, proofs = zip(*(enclosures(row, c, qr, br) for row in rows))
        events = collect(c, zip(rows, witnesses))
        n = len(rows)
        lk = [[0] * n for _ in rows]
        for e in events:
            i, j = e.a.f.ident[0], e.d.f.ident[0]
            if i != j:
                lk[i][j] += 1 if e.flip else -1
                lk[j][i] = lk[i][j]
        assert all(v % 2 == 0 for row in lk for v in row)
        return dict(
            **diagram(events, list(range(n))),
            knots=[diagram(events, [i]) for i in range(n)],
            tilt=str(tilt),
            params=params,
            linking=[[v // 2 for v in row] for row in lk],
            proofs=proofs,
        )


def ribbon(diagram):
    """Recognise a 2-cable by verifying the full pattern of oriented visits.

    Return None on failure. The first and second strand each make n visits.
    The returned starting offsets are zero-based. The first strand starts
    to the left iff left is true. Every half twist swaps lane assignments.
    """
    pd = diagram["pd"]
    n = len(pd)
    # Each lane has n visits for an ordinary 2-cable.
    if n < 3 or diagram["visits"] != [n, n]:
        return None

    def successor(i):
        return 1 + (i - 1) // n * n + i % n

    step = {}
    for k, (x, y, u, z) in enumerate(pd):
        assert successor(x) == u
        sign = successor(z) == y
        assert sign or successor(y) == z
        step[x] = (k, False, sign)
        step[z if sign else y] = (k, True, sign)
    for begin in (0, 1):
        for offset in range(n):
            for left in (True, False):
                i = 0
                L = left
                seen = [[], []]
                twists = []
                while i < n:
                    a, b = (begin + i) % n + 1, n + 1 + (offset + i) % n
                    if not L:
                        a, b = b, a
                    k, over, pos = step[a]
                    h, _, _ = step[b]
                    if k == h:
                        if over != pos:
                            break
                        twists.append(i)
                        L = not L
                        i += 1
                    else:
                        if i + 2 > n:
                            break
                        t, r = successor(a), successor(b)
                        if any(step[z][1:] != (over, pos) for z in (b, t, r)):
                            break
                        m, q = step[t][0], step[r][0]
                        # Canonical 2x2 array. Rows are over lanes (L,R)
                        # and columns are under lanes (L,R). Independently
                        # reconstruct the same ordered grid from each visit.
                        if over:
                            box = (k, m, h, q) if pos else (m, k, q, h)
                        else:
                            box = (m, q, k, h) if pos else (k, h, m, q)
                        if len(set(box)) != 4:
                            break
                        seen[over].append(box)
                        i += 2
                if i == n and L == left and sorted(seen[0]) == sorted(seen[1]):
                    return {
                        "offsets": [begin, offset],
                        "left": left,
                        "grids": len(seen[0]),
                        "half_twists": twists,
                    }
