"""One full beta window for every setting of the other three circuit controls."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

from barriers import (
    MESH,
    PROOF_DPS,
    Barrier,
    I,
    J,
    b,
    bound,
    contains,
    ctx,
    data,
    identity,
    mat,
    pairs,
    radii,
    vector,
)
from tube import linear, roots


def solve(A, rhs=None):
    """Solve a bordered system on a whole cell with a quadratic predictor."""
    n = A[0].nrows() - 1
    C = A[0].mid().inv().mid()
    H = [C * M for M in A]
    if rhs is None:
        f = [C * vector([0] * n + [1])] + [mat(n + 1, 1)] * 15
    else:
        f = [C * vector([x[i] for x in rhs]) for i in range(16)]
    w = [f[0].mid()]
    w.extend([(f[i] - H[i] * w[0]).mid() for i in range(1, 5)])
    r = [f[0] - H[0] * w[0]]
    r.extend([f[i] - H[i] * w[0] - H[0] * w[i] for i in range(1, 5)])
    for k, (i, j) in enumerate(pairs):
        u = f[k + 5] - H[k + 5] * w[0] - H[i + 1] * w[j + 1]
        if i != j:
            u -= H[j + 1] * w[i + 1]
        w.append(u.mid())
        r.append(u - H[0] * w[-1])

    def tail(coefs):
        return sum((c * I for c in coefs), coefs[0] * b(0))

    def parts(vals):
        return tail(vals[1:5]), tail(vals[5:15])

    L, Q = parts(H)
    l, q = parts(w)
    r.append(f[-1] - L * q - Q * (l + q) - H[-1] * (w[0] + l + q))
    E = identity(n + 1) - bound(H)
    d, _eta = radii(E, bound(r).entries())
    return [J(0, [v[i, 0] for v in w], d=I * d[i]) for i in range(n + 1)]


def change(P, X, V, W, word, mark):
    """Compute -B'_m W at zeros of W_beta. Only the state block contributes."""
    a, h, k, _T = P
    n = len(X) - 1
    modes = [roots(a, h, k, X[-1], outer) for outer in (False, True)]
    out = []
    for i in range(n // 3):
        l = 3 * i
        j = (l + 3) % n
        c, pair = modes[(i + 1) % 2]
        c = c * word[i // 2]
        t = X[l + 2]
        for ix, (r, L, q, db, dq) in enumerate(pair):
            e = 1 if (r.x + r.d).real < 0 else -1
            assert e * (r.x + r.d).real < 0
            u, v = (l, j) if e == 1 else (j, l)
            su = -1 if u == 0 and j == 0 else 1
            sv = -1 if v == 0 and j == 0 else 1
            mu = su * mark if su < 0 else 1
            mv = sv * mark if sv < 0 else 1
            R = e * r
            dR = e * db * V[-1]
            E = (R * t).exp()
            delta = R * V[l + 2] + dR * t
            start = su * (word[u // 6] + L * X[u] + q * X[u + 1]) + c * (q - 1)
            dstart = (
                su * (L * V[u] + q * V[u + 1])
                + (su * (db * X[u] + dq * X[u + 1]) + c * dq) * V[-1]
            )
            val = mu * (L * W[u] + q * W[u + 1]) + R * start * W[l + 2]
            deriv = (
                mu * (db * W[u] + dq * W[u + 1]) * V[-1]
                + (dR * start + R * dstart) * W[l + 2]
            )
            res = E * (delta * val + deriv) - mv * (db * W[v] + dq * W[v + 1]) * V[-1]
            for key in ["real", "imag"] if ix else ["real"]:
                out.append(
                    [-getattr(x, key) for x in res.p] + [-getattr(res.d + res.r, key)]
                )
    out.append([b(0)] * 16)
    return out


def enclosure(t):
    return (t.x + t.d).real


def audit(br, s, h):
    """Bound beta_T and the oriented crossing speed of every possible edge."""
    n = br.n
    cell = br.cell(s, h)
    q, v, tol, *_ = cell
    P = br.pars(
        [
            J(w, [r if i == j else b(0) for j in range(4)])
            for i, (w, r) in enumerate(zip(s, h))
        ]
    )
    X = [J(w, [v[i, j] for j in range(4)], d=I * tol[i]) for i, w in enumerate(q)]
    L = sum(
        (-1 - enclosure(P[1 if i % 2 else 2])) * enclosure(t)
        for i, t in enumerate(X[2:-1:3])
    )
    assert L < 0
    _, A = linear(P, X, br.word, br.k)
    result = []
    for mark in [1, -1]:
        if mark == -1:
            for row in A:
                for i in range(n - 3, n):
                    for j in (0, 1):
                        row[i, j] = -row[i, j]
        W = solve(A)
        if mark == 1:
            V = W
        w = enclosure(W[-1])
        if w.contains(0):
            d = solve(A, change(P, X, V, W, br.word, mark))
            result.append((w, enclosure(d[-1])))
        else:
            result.append((w, None))
    return result, cell


SCALE = 10**14


def signed(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def lower(x):
    return int((x * SCALE).lower().floor().unique_fmpz())


def upper(x):
    return int((x * SCALE).upper().ceil().unique_fmpz())


def decimal_bound(k):
    return f"{k // SCALE}.{k % SCALE:014d}"


def band(key):
    return (b("-.117"), b(".045")) if key == "E12" else (b(0), b(".045"))


def batch(job):
    key, path, indices = job
    rows = data(path)
    ctx.dps = PROOF_DPS
    br = Barrier(rows[key])
    h = [b(1) / n for n in MESH[key]]
    rows = []
    center, radius = band(key)
    for j in range(MESH[key][-1]):
        s = [-1 + t * (2 * i + 1) for i, t in zip((*indices, j), h)]
        vals, cell = audit(br, s, h)
        assert all(d is None or not d.contains(0) for w, d in vals)
        rows.append(
            (
                [signed(w) for w, d in vals],
                [signed(d) if d is not None else 0 for w, d in vals],
                upper(abs(vals[0][0]) * 2 * h[-1] * abs(br.d[-1])),
            )
        )
        if j == MESH[key][-1] // 2 - 1:
            # An additional short, strictly stable interval gives a uniform lower bound.
            point = s[:-1] + [center]
            middle, central = audit(br, point, h[:-1] + [radius])
            signs = [signed(w) for w, d in middle]
            assert 0 not in signs, (key, indices, signs)
            p = br.pars(point)
            y = br.chart(p).enclose(central[0], T=p[-1])
            xi = [b(0)] * 3 + [(center - s[-1]) / h[-1]]
            assert abs(xi[-1]) < 1 or (center == 0 and MESH[key][-1] % 2 == 0)
            assert contains(cell, xi, y) and contains(central, [b(0)] * 4, y)
            lo = lower(abs(middle[0][0]) * 2 * radius * abs(br.d[-1]))
            assert lo > 0
    return key, signed(br.d[-1]), rows, signs, lo


def summary(key, groups):
    slope = []
    for i in [0, 1]:
        directions = {d[i] for _, _, rows, _, _ in groups for _, d, _ in rows if d[i]}
        assert len(directions) == 1
        slope.append(directions.pop())
    assert slope[0] == -1
    limits = []
    for _, axis, rows, signs, lo in groups:
        interior = [-slope[0] * axis, slope[1] * axis]
        assert signs == interior
        hi = sum(
            piece
            for w, d, piece in rows
            if all(not x or x == y for x, y in zip(w, interior))
        )
        assert 0 < lo < hi
        limits.append((lo, hi))
    return {
        "id": key,
        "direction_plus": slope[0],
        "direction_minus": slope[1],
        "band": [str(t.mid().str(7, radius=False)) for t in band(key)],
        "n_controls": len(groups),
        "lower": decimal_bound(min(x for x, y in limits)),
        "upper": decimal_bound(max(y for x, y in limits)),
    }


def uniform(keys, path, jobs):
    tasks = [
        (key, path, idx)
        for key in keys
        for idx in product(*(range(v) for v in MESH[key][:-1]))
    ]
    with ProcessPoolExecutor(jobs) as pool:
        rows = list(pool.map(batch, tasks))
    return [summary(key, [r for r in rows if r[0] == key]) for key in keys]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+", choices=MESH, default=list(MESH))
    args = parser.parse_args()
    print(json.dumps(uniform(args.id, args.roots, args.jobs), indent=2))
