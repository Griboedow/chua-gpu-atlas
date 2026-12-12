"""Interval certificate of one right-lobe disk, its twist and its core arc."""

import hashlib
import json
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results/chua-torus-geometry"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "research/chua_layer_atlas"))
from research.chua_flights.chua_interval_map import IntervalHalfMap, col, eye, midpoint
from isotopy import prepare, prove, unpack_witness

from validate import normalized

if not __debug__:
    raise RuntimeError("Enable assertions for the checks")

LIMITS = (("-.072661", "-.066924"), (".840810", ".840859"), ("14.307912", "14.307922"))


def coords():
    R = mat([[b("-.664"), b("-.2")], [b("1.68"), b("-1")]])
    return R, R.inv()


def norm(T):
    return max(
        sum(T[i, j].abs_upper() for j in range(T.ncols())).upper()
        for i in range(T.nrows())
    )


def pad(T, error):
    return T + mat([[b(0, error) for j in range(T.ncols())] for i in range(T.nrows())])


def vary_time(A, dt, E):
    """Enclose exp(A dt) E by the degree four Taylor polynomial with a norm bound."""
    W = A * dt
    n = norm(W)
    return pad(
        E + W * (E + W * (E / 2 + W * (E / 6 + W * (E / 24)))),
        norm(E) * n**5 * n.exp() / 120,
    )


def vary_beta(flow, beta, r, t):
    """Enclose the exponential and its beta derivative at a fixed time."""
    assert 0 < t and 14 < beta < 15
    A, _c, G = flow.matrices(beta.mid(), r)
    E, F, Q = flow.exponential_derivatives(A, G, t, 2)
    db = beta - beta.mid()
    # In coordinates scaled by diag(3,1,4) the infinity norms of A and
    # its beta derivative are at most 8 and 1/4. Undoing this costs ≤4.
    d = db.abs_upper() * t / 4
    e = (8 * t + d).exp()
    return (
        E,
        F,
        pad(E + db * F + db * db * Q / 2, 4 * e * d**3 / 6),
        pad(F + db * Q, e * t * d**2 / 2),
    )


def insert(C, J, j, v, E, F, V):
    # Flight j unknowns are its duration and its terminal (y,z).
    for i in range(3):
        row = 3 * j + i
        C[row, 3 * j] = v[i, 0]
        if i:
            C[row, 3 * j + i] = -1
        J[row, 2] = F[i, 0]
        for k in (1, 2):
            if j:
                C[row, 3 * (j - 1) + k] = E[i, k]
            else:
                for l in (0, 1):
                    J[row, l] += E[i, k] * V[k - 1, l]


def nominal(flow, x, beta, V):
    z0 = V * midpoint(x)
    point = col([0, *z0.entries()])
    times = flow.schedule(list(z0.entries()), beta)
    C, J = mat(15, 15), mat(15, 3)
    arcs = []
    for j, (r, tar, guess) in enumerate(
        zip(flow.regions, flow.targets, times, strict=True)
    ):
        A, c, _ = flow.matrices(beta.mid(), r)
        t = flow.crossing(A, c, point, tar, guess)
        E, F, EI, FI = vary_beta(flow, beta, r, t)
        ds = E * (point - c)
        insert(C, J, j, A * ds, E, F * (point - c), V)
        arcs.append((r, point, t, EI, FI))
        point = c + ds
        point[0, 0] = tar
    return C, J, arcs, point


def derivative(flow, x, beta, V, p, arcs):
    C, J = mat(15, 15), mat(15, 3)
    for j, (r, s, t, E, F) in enumerate(arcs):
        A, c, _ = flow.matrices(beta, r)
        if j == 0:
            start = col([0, *(V * x).entries()])
        else:
            start = s + col([0, p[3 * j - 2, 0], p[3 * j - 1, 0]])
        dt = p[3 * j, 0]
        assert t + dt > 0
        z = start - c
        end = E * z
        # The derivative of the short extra flight contributes a
        # Duhamel integral bounded by |dt| exp(norm(A)|dt|) norm(end).
        zbeta = pad(
            vary_time(A, dt, F * z), norm(end) * abs(dt) * (norm(A) * abs(dt)).exp()
        )
        insert(C, J, j, A * vary_time(A, dt, end), vary_time(A, dt, E), zbeta, V)
    return C, J


def inflate(v, ratio, extra):
    return col([b(0, z.abs_upper() * b(ratio) + b(extra)) for z in v.entries()])


def inside(x, y):
    return all(
        a.contains_interior(z) for a, z in zip(x.entries(), y.entries(), strict=True)
    )


def box(flow, x, beta):
    R, V = coords()
    delta = col([q - q.mid() for q in x.entries()] + [beta - beta.mid()])
    C, J, arcs, final = nominal(flow, x, beta, V)
    U = midpoint(C).inv()
    p = inflate(U * J * delta, "1.17", "1e-7")
    for n in range(9):
        # Precondition all fifteen matching equations at once.
        C, J = derivative(flow, x, beta, V, p, arcs)
        M = eye(15) - U * C
        P = -U * J
        if not norm(M) < b(".95"):
            raise ValueError("contraction")
        Y = P * delta + M * p
        if inside(p, Y):
            break
        p = inflate(Y, "1.15", "1e-7")
    else:
        raise ValueError("root box")
    # The derivative in b satisfies w = P[:,1] + M w.
    q = col([P[i, 1] for i in range(15)])
    w = inflate(q, "1.5", "1e-10")
    for n in range(12):
        out = q + M * w
        if inside(w, out):
            break
        w = inflate(out, "1.2", "1e-10")
    else:
        raise ValueError("derivative box")
    twist = (-R * col([out[13, 0], out[14, 0]]))[0, 0]
    starts = [col([0, *(V * x).entries()])]
    for j, s in enumerate([a[1] for a in arcs[1:]] + [final]):
        starts.append(s + col([0, p[3 * j + 1, 0], p[3 * j + 2, 0]]))
    assert starts[0][1, 0] > 0 > starts[-1][1, 0]
    return twist, [
        (starts[j], t + p[3 * j, 0], starts[j + 1])
        for j, (_, _, t, _, _) in enumerate(arcs)
    ]


def interval(x, y):
    return b(x).union(b(y))


def cell(ranges, ns, ids):
    return [
        interval(b(x) + (b(y) - b(x)) * i / n, b(x) + (b(y) - b(x)) * (i + 1) / n)
        for (x, y), n, i in zip(ranges, ns, ids, strict=True)
    ]


def hull(xs):
    it = iter(xs)
    v = next(it)
    for x in it:
        v = v.union(x)
    return v


def matrix_hull(mats):
    return col([hull(xs) for xs in zip(*(m.entries() for m in mats), strict=True)])


def arcs_hull(samples):
    return [
        (
            matrix_hull(s[0] for s in row),
            hull(s[1] for s in row),
            matrix_hull(s[2] for s in row),
        )
        for row in zip(*samples, strict=True)
    ]


def check_paths(flow, beta, arcs, table):
    N = 64
    step = b(1) / N
    for j, (r, (start, T, finish)) in enumerate(zip(flow.regions, arcs, strict=True)):
        A, c, _ = flow.matrices(beta, r)
        assert T > 4 * step
        for sign, pos in [(1, start), (-1, finish)]:
            # One short endpoint collar per end.
            end = c + vary_time(A, b(2, 2) * step * sign, pos - c)
            direction = (
                1 if r or (j == 0 and sign == 1) or (j == 4 and sign == -1) else -1
            )
            assert sign * direction * (A * (end - c))[0, 0] > 0, (j, sign, "monotone")
            if not r:
                if direction > 0:
                    assert end[0, 0] < 1
                else:
                    assert end[0, 0] > 0
        k = 4
        while not k * step > T - 4 * step:
            if (r, k) not in table:
                mid = (k + b(".5")) * step
                E = vary_beta(flow, beta, r, mid)[2]
                table[r, k] = E
            x = (c + vary_time(A, b(0, step / 2), table[r, k] * (start - c)))[0, 0]
            assert x > 1 if r else 0 < x < 1, (j, k, x)
            k += 1


def cover(n=512):
    assert n > 0 and n % 16 == 0
    flow = IntervalHalfMap(50)
    tws = []
    paths = []
    table = {}
    for i in range(n):
        a, d, beta = cell(LIMITS, (n, 1, 1), (i, 0, 0))
        w, arcs = box(flow, col([a, d]), beta)
        tws.append(w)
        paths.append(arcs)
        if i % 16 == 15:
            check_paths(flow, beta, arcs_hull(paths), table)
            paths = []
    assert not paths
    assert all(b("-.46") < w < b("-.12") for w in tws)
    return {
        "limits_a_b_beta": LIMITS,
        "cells": n,
        "flight_groups": n // 16,
        "twist_lower": "-0.46",
        "twist_upper": "-0.12",
    }


def core():
    row = json.loads((RESULTS / "S08.json").read_text())
    witness = []
    meta = normalized(row, witness=witness)
    assert meta["returns"] == 1 and row["inv"] == -1
    arcs = unpack_witness(row, witness)
    pts, cells = prepare(arcs, -1, 64)
    prove(cells, arcs, physical_cones=True)
    records = json.loads(
        (RESULTS.parent / "chua-extended-knots/diagrams.json").read_text()
    )
    std = records["S08"]
    assert std["signature"] == "a" and std["knot"] == "unknot"
    assert (
        hashlib.sha256(json.dumps(pts, separators=(",", ":")).encode()).hexdigest()
        == std["sha256"]
    )
    r, A, c, v, t = arcs[-1]
    assert r == 0
    beta = -A[2, 1]
    flow = IntervalHalfMap(50)
    u = flow.crossing(A, c, v, 0, 0.414)
    point = (A * u).exp() * v
    assert 0 < u < t and point[1, 0] > 0
    x = coords()[0] * col([point[1, 0], point[2, 0]])
    return col([*x.entries(), beta])


def reference_arc(n=128, group=8):
    assert n > 0 and group > 0 and n % group == 0
    start = core()
    f = IntervalHalfMap(50)
    end = col([q.mid() for q in cell(LIMITS, (1, 1, 1), (0, 0, 0))])
    paths = []
    bs = []
    for i in range(n):
        pos = start + interval(i, i + 1) / n * (end - start)
        beta = pos[2, 0]
        _, arcs = box(f, col([pos[0, 0], pos[1, 0]]), beta)
        paths.append(arcs)
        bs.append(beta)
        if i % group == group - 1:
            check_paths(f, hull(bs), arcs_hull(paths), {})
            paths = []
            bs = []
    assert not paths
    return {
        "S08_a_b_beta": [v.str(23) for v in start.entries()],
        "cells": n,
        "flight_groups": n // group,
        "signature": "a",
    }


if __name__ == "__main__":
    print(json.dumps({"reference": reference_arc(), "disk": cover()}, indent=2))
