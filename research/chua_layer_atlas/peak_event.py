"""Interval test for creation or loss of two voltage extrema on a regular marker."""

import argparse
import json
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from validate import certify_path, data, identity, norm, shifted

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from enclose import propagate
from polish import equations, parts


def frechet(A, dA, t):
    block = mat(6, 6)
    for i in range(3):
        for j in range(3):
            block[i, j] = block[i + 3, j + 3] = A[i, j]
            block[i, j + 3] = dA[i, j]
    M = (block * t).exp()
    return tuple(
        mat(3, 3, [M[i, j + k] for i in range(3) for j in range(3)]) for k in (0, 3)
    )


def system(args, word, s, lam, flight, direction):
    p, a, h = args[:-2], args[-2], args[-1]
    da, dm, dn = direction
    alpha, m0, m1 = b(9) + a * da, -b(8) / 7 + a * dm, -b(5) / 7 + a * dn
    field = shifted([a * v for v in direction])
    F, J, D = equations(p, word, lam, s, field_fn=field)
    n = len(p)
    g, H = mat(n + 2, 1), mat(n + 2, n + 2)
    for i in range(n):
        g[i, 0] = F[i, 0]
        for j in range(n):
            H[i, j] = J[i, j]
    P, Q, R = identity(3), mat(3, 3), b(0)
    for i in range(2 * len(word)):
        A, c, U, t = parts(p, word, i, field)
        reg = word[i // 2] if i % 2 == 0 else 0
        m, dmj = (m1, dn) if reg else (m0, dm)
        dA = mat([[-da * (1 + m) - alpha * dmj, da, 0], [0] * 3, [0] * 3])
        dc = mat([[1], [0], [-1]]) * (
            reg * ((1 + m0) * dn - (1 + m1) * dm) / (1 + m1) ** 2
        )
        E, dE = frechet(A, dA, t)
        col = dc + dE * (U - c) - E * dc
        for j in range(3):
            H[3 * i + j, n] = col[j, 0]
        R += t * dA.trace()
        P, Q = E * P, dE * P + E * Q
        if i != flight:
            continue
        L, dL = frechet(A, dA, h)
        B = mat([[0, 0], [1, 0], [0, 1]])
        u = L * (U - c)
        du = dL * (U - c) - L * dc
        db = frechet(A, mat([[0] * 3, [0] * 3, [0, -1, 0]]), h)[1] * (U - c)
        dB = L * B
        for j in range(n, n + 2):
            db = A * db + mat([[0], [0], [-u[1, 0]]])
            du = A * du + dA * u
            dB = A * dB
            u = A * u
            g[j, 0] = u[0, 0]
            H[j, 3 * i], H[j, 3 * i + 1] = dB[0, 0], dB[0, 1]
            H[j, n - 1] = db[0, 0]
            H[j, n] = du[0, 0]
            H[j, n + 1] = (A * u)[0, 0]
    H[n - 1, n] = s * (Q.trace() - D * R / lam)
    return g, H, D, J, field


def check(row, flight, time, fraction, direction):
    word, s = data(row)
    ctx.dps = 120
    lam = b(-s) / 2
    direction = list(map(b, direction))

    def fun(z):
        return system(z, word, s, lam, flight, direction)

    p = [b(str(v)).mid() for X, t in zip(row["states"], row["t"]) for v in [*X[1:], t]]
    p.extend([b(row["beta"]).mid(), b(fraction).mid(), b(time).mid()])
    for _ in range(14):
        f, H, *_ = fun(p)
        if norm(f) < b("1e-74"):
            break
        p = [(x - d).mid() for x, d in zip(p, H.mid().solve(f.mid()).entries())]
    f = fun(p)[0]
    radius = b("1e-40")
    X = [x + b(0, radius) for x in p]
    _, H, D, J, field = fun(X)
    C = H.mid().inv().mid()
    ratio = norm(C * f) / radius + norm(identity(len(p)) - C * H)
    assert ratio < 1 and 0 < D < abs(lam)
    n = len(p) - 2
    Y = J.mid().inv().mid()
    assert norm(identity(n) - Y * J) < 1
    # Tangent of the regular marker at fixed flight time.
    v = J.solve(mat(n, 1, [-H[i, n] for i in range(n)]))
    speed_s = H[n, n] + sum(H[n, i] * v[i, 0] for i in range(n))
    third = H[n + 1, n + 1]
    assert not (third * speed_s).contains(0)
    turns = 0
    hits = []
    for i in range(2 * len(word)):
        A, c, U, T = parts(X[:-2], word, i, field)
        entry = word[i // 2]
        stop = word[((i + 1) // 2) % len(word)] * (s if i + 1 == 2 * len(word) else 1)
        reg = entry if i % 2 == 0 else 0
        assert T > 0 and (1 if reg else -1) * entry * (A * (U - c))[0, 0] > 0
        if reg:
            hits.append((entry, U[1, 0], U[2, 0]))
        if i != flight:
            turns += certify_path(A, c, U - c, T, reg, entry, stop)[1]
            continue
        # The central flight has one stationary inflection, is strictly
        # monotone elsewhere and traverses the whole interval (-1,1).
        h = X[-1]
        assert reg == 0 and 0 < h < T and entry == -stop and stop * third > 0
        Y = propagate(A, U - c, h)
        assert not Y[0, 0].contains(0)
        stack = [(b(0), b(1), 0)]
        while stack:
            l, r, k = stack.pop()
            assert k < 30
            t = l.union(r) * T
            W = A * propagate(A, U - c, t)
            if stop * W[0, 0] > 0:
                continue
            hull = propagate(A, U - c, t.union(h))
            if stop * (A * (A * (A * hull)))[0, 0] > 0:
                continue
            m = (l + r) / 2
            stack.extend([(l, m, k + 1), (m, r, k + 1)])
    hits += [(-r, -y, -z) for r, y, z in hits]
    for i, (r, y, z) in enumerate(hits):
        for q, u, v in hits[i + 1 :]:
            assert r != q or not y.overlaps(u) or not z.overlaps(v)
    bfactor = 1 if s == 1 else 2
    assert turns * bfactor % 2 == 0
    low = turns * bfactor // 2
    counts = [low + bfactor, low] if third * speed_s > 0 else [low, low + bfactor]
    return {
        "id": row["id"],
        "fraction": X[-2].str(24),
        "flight": flight,
        "time": X[-1].str(24),
        "beta": X[-3].str(24),
        "parameter_derivative": speed_s.str(18),
        "third_derivative": third.str(18),
        "nearby_peak_counts": counts,
        "ratio": ratio.str(12),
    }


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("input", type=argparse.FileType("r"))
    args = a.parse_args()
    row = next(r for r in json.load(args.input) if r["id"] == "word14_3")
    print(
        json.dumps(
            check(row, 9, "1.145", ".05", [".006", "-.00035", ".00027"]), indent=2
        )
    )
