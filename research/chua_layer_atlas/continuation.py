"""Certify a continuous branch of normalized Chua orbits up to its fold.

Use beta as the parameter. All interval evaluations are independent
of the floating-point proposals used to choose centers and box radii.
"""

import argparse
import json
import multiprocessing as mp
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import itertools

import numpy as np
from approach import FRACTIONS, SHIFT, adaptive
from flight_bounds import verify_flights
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx
from fold import field, model
from fold_inverse import anchor, inverse
from scipy.optimize import root
from validate import data, identity, norm, normalized, parts
from window import BASE, augmented, unpack


def initialize(seed):
    global row, word, s, direction, args
    row = seed
    word, s = data(row)
    assert row["id"] == "word14_23" and s == 1
    with ctx.workdps(140):
        direction = [b(t) for t in SHIFT]
        args = word, s, b(-1) / 2, direction
    ctx.dps = 65


def vec(z):
    return mat(len(z), 1, list(z))


def box(R):
    return [b(0, str(x)) for x in R]


def refine_proposal(u, B):
    y = [b(float(v)) for v in u]
    beta = b(float(B))
    for _ in range(5):
        f, J, _, _ = model(y, beta, *args)
        z = J.mid().solve(f.mid())
        y = [(v - t).mid() for v, t in zip(y, z.entries())]
    return y, beta


def frechet(A, t, dA, db):
    M = mat(9, 9)
    for j in range(3):
        for k in range(3):
            for l in range(3):
                M[3 * l + j, 3 * l + k] = A[j, k]
            M[j, k + 3] = dA[j, k]
            M[j, k + 6] = db[j, k]
    H = (M * t).exp()
    return [
        mat(3, 3, [H[i, j + 3 * k] for i in range(3) for j in range(3)])
        for k in range(3)
    ]


def projected(y, beta, args):
    """Shooting and signed transverse trace on the outward and inward sections.

    The off-root extension projects along the field at the next state V.
    Only at a root need that state coincide with the propagated endpoint.
    """
    word, s, lam, direction = args
    n = 2 * len(word)
    m = 3 * n + 1
    assert s == 1
    F, J, g = mat(m, 1), mat(m, m), mat(m, 1)
    a = y[-1]
    da, dm, dn = direction
    alpha = 9 + a * da
    m0 = -b(8) / 7 + a * dm
    m1 = -b(5) / 7 + a * dn
    p = y[:-1] + [beta]
    point = field(a, direction)
    P = []
    grads = []
    det = b(0)
    detg = mat(m, 1)
    db = mat(3, 3)
    db[2, 1] = -1
    pc = field(a.mid(), direction)
    for i in range(n):
        k = 3 * i
        nx = (k + 3) % (3 * n)
        A, c, X, t = parts(p, word, i, point)
        _, _, V, _ = parts(p, word, (i + 1) % n, point)
        r = word[i // 2] if i % 2 == 0 else 0
        dal = -da * (1 + (m1 if r else m0)) - alpha * (dn if r else dm)
        dA = mat([[dal, da, 0], [0, 0, 0], [0, 0, 0]])
        dc0 = (r * (dn - dm) - c[0, 0] * dn) / (1 + m1)
        dc = mat([[dc0], [0], [-dc0]])
        E, Ea, Eb = frechet(A, t, dA, db)
        A0, _ = pc(beta.mid(), r)
        E0 = (A0 * t.mid()).exp()
        E = E0 + (A * E) * (t - t.mid()) + Ea * (a - a.mid()) + Eb * (beta - beta.mid())
        Et = A * E
        r = E * (X - c) + c - V
        dt = Et * (X - c)
        dfa = Ea * (X - c) + dc - E * dc
        dfb = Eb * (X - c)
        for j in range(3):
            F[k + j, 0] = r[j, 0]
            J[k + j, k], J[k + j, k + 1], J[k + j, k + 2] = E[j, 1], E[j, 2], dt[j, 0]
            J[k + j, m - 1] = dfa[j, 0]
            g[k + j, 0] = dfb[j, 0]
            if j:
                J[k + j, nx + j - 1] = -1
        det += A.trace() * t
        detg[k + 2, 0] = A.trace()
        detg[m - 1, 0] += dal * t
        z = A * (V - c)
        z0 = z[0, 0]
        assert not z0.contains(0)
        l = [z[j + 1, 0] / z0 for j in range(2)]

        def project(H, l=l):
            return mat(
                2,
                2,
                [
                    H[j + 1, k + 1] - l[j] * H[0, k + 1]
                    for j in range(2)
                    for k in range(2)
                ],
            )

        def rel(dz, l=l, E=E, z0=z0):
            return mat(
                2,
                2,
                [
                    -(dz[j + 1, 0] - l[j] * dz[0, 0]) * E[0, k + 1] / z0
                    for j in range(2)
                    for k in range(2)
                ],
            )

        P.append(project(E))
        grads.append(
            [
                project(Et),
                rel(mat([[A[j, 1]] for j in range(3)])),
                rel(mat([[A[j, 2]] for j in range(3)])),
                project(Ea) + rel(dA * (V - c) - A * dc),
                project(Eb) + rel(db * (V - c)),
            ]
        )
    Q = {}

    def prod(i, j):
        k = (i + j) // 2
        q = P[i] if j == i + 1 else prod(k, j) * prod(i, k)
        Q[i, j] = q
        return q

    D = det.exp()
    F[m - 1, 0] = prod(0, n).trace() - lam - D / lam

    def deriv(i, j, tail, prefix):
        if j > i + 1:
            k = (i + j) // 2
            deriv(i, k, tail * Q[k, j], prefix)
            deriv(k, j, tail, Q[i, k] * prefix)
            return
        L = prefix * tail
        nx = (3 * i + 3) % (3 * n)
        for k, G in zip([3 * i + 2, nx, nx + 1, m - 1], grads[i][:4]):
            J[m - 1, k] += (L * G).trace()
        g[m - 1, 0] += (L * grads[i][4]).trace()

    deriv(0, n, identity(2), identity(2))
    for k in range(m):
        J[m - 1, k] -= D * detg[k, 0] / lam
    return F, J, g, D


def frechet2(A, t, dA, db, d2A):
    """Entries of exp(A t) in the basis 1, da, db, da², da db, db²."""
    M = mat(18, 18)
    for j in range(3):
        for k in range(3):
            for l in range(6):
                M[3 * l + j, 3 * l + k] = A[j, k]
            for l, u in [(0, 1), (1, 3), (2, 4)]:
                M[3 * l + j, k + 3 * u] = dA[j, k]
            for l, u in [(0, 2), (1, 4), (2, 5)]:
                M[3 * l + j, k + 3 * u] = db[j, k]
    M[0, 9] = d2A * b(0.5)
    H = (M * t).exp()
    E, Ea, Eb, Eaa, Eab, Ebb = [
        mat(3, 3, [H[i, j + 3 * k] for i in range(3) for j in range(3)])
        for k in range(6)
    ]
    return E, Ea, Eb, Eaa * 2, Eab, Ebb * 2


def hess(y, beta, args, vv):
    """Directional derivatives of the shooting Jacobian. Leave the last row zero."""
    word, s, _lam, direction = args
    n = 2 * len(word)
    m = 3 * n + 1
    assert s == 1
    a = y[-1]
    da, dm, dn = direction
    alpha = 9 + a * da
    m0 = -b(8) / 7 + a * dm
    m1 = -b(5) / 7 + a * dn
    p = y[:-1] + [beta]
    point = field(a, direction)
    pc = field(a.mid(), direction)
    db = mat(3, 3)
    db[2, 1] = -1
    out = [mat(m, m + 1) for v in vv]
    I = identity(3)
    for i in range(n):
        k = 3 * i
        A, c, X, t = parts(p, word, i, point)
        r = word[i // 2] if i % 2 == 0 else 0
        dal = -da * (1 + (m1 if r else m0)) - alpha * (dn if r else dm)
        dA = mat([[dal, da, 0], [0, 0, 0], [0, 0, 0]])
        dc0 = (r * (dn - dm) - c[0, 0] * dn) / (1 + m1)
        dc = mat([[dc0], [0], [-dc0]])
        dc2 = dc * (-2 * dn / (1 + m1))
        d2A = -2 * da * (dn if r else dm)
        E, Ea, Eb, Eaa, Eab, Ebb = frechet2(A, t, dA, db, d2A)
        A0, _ = pc(beta.mid(), r)
        dA0 = mat(
            [
                [
                    -da
                    * (
                        1
                        + (-b(5) / 7 + a.mid() * dn if r else -b(8) / 7 + a.mid() * dm)
                    )
                    - (9 + a.mid() * da) * (dn if r else dm),
                    da,
                    0,
                ],
                [0, 0, 0],
                [0, 0, 0],
            ]
        )
        E0, Ea0, Eb0 = frechet(A0, t.mid(), dA0, db)
        Et = A * E
        Eat = dA * E + A * Ea
        Ebt = db * E + A * Eb
        Ea = Ea0 + Eat * (t - t.mid()) + Eaa * (a - a.mid()) + Eab * (beta - beta.mid())
        Eb = Eb0 + Ebt * (t - t.mid()) + Eab * (a - a.mid()) + Ebb * (beta - beta.mid())
        E = E0 + Et * (t - t.mid()) + Ea * (a - a.mid()) + Eb * (beta - beta.mid())
        Et = A * E
        Eat = dA * E + A * Ea
        Ebt = db * E + A * Eb
        for v, H in zip(vv, out):
            va, vb, vt = v[-2], v[-1], v[k + 2]
            Ed = Ea * va + Eb * vb + Et * vt
            Ead = Eaa * va + Eab * vb + Eat * vt
            Ebd = Eab * va + Ebb * vb + Ebt * vt
            Y = X - c
            Z = mat([[0], [v[k]], [v[k + 1]]]) - dc * va
            dt = (dA * va + db * vb) * (E * Y) + A * (Ed * Y + E * Z)
            dfa = Ead * Y + Ea * Z - Ed * dc + (I - E) * dc2 * va
            dfb = Ebd * Y + Eb * Z
            for j in range(3):
                H[k + j, k], H[k + j, k + 1], H[k + j, k + 2] = (
                    Ed[j, 1],
                    Ed[j, 2],
                    dt[j, 0],
                )
                H[k + j, m - 1] = dfa[j, 0]
                H[k + j, m] = dfb[j, 0]
    return out


def checkfit(y, beta, c, j, g, f, v, h, R):
    """Enclose roots y + t*v + h*w on |t| <= h with |w_i| <= R_i."""
    n = len(y)
    z = b(0, h)
    w = box(R)
    Y = [p + (q + r) * z for p, q, r in zip(y, v, w)]
    _, J, G, D = projected(Y, beta + z, args)
    assert 0 < D < b("0.5")
    # Differentiate the first rows along (v,1) and the independently
    # varying correction (w,0). Enclose the multiplier row directly.
    H, L = hess(Y, beta + z, args, [v + [b(1)], w + [b(0)]])
    row = mat(n, n)
    for k in range(n):
        row[n - 1, k] = J[n - 1, k] - j[n - 1, k]
    dr = mat(n, 1)
    dr[n - 1, 0] = (G + J * vec(v))[n - 1, 0] - (g + j * vec(v))[n - 1, 0]
    W = c * H
    P = c * L
    # E encloses I-C*G_y on the tube. d encloses C*G' applied to
    # (v,1) on its center line, with preconditioning before scaling.
    E = identity(n) - c * (j + row)
    for i in range(n):
        for k in range(n):
            E[i, k] -= (W[i, k] + P[i, k]) * z
    d = (W * vec(v + [b(1)])) * z + c * (g + j * vec(v) + dr)
    rhs = E * vec(w) + d
    new = [
        u.abs_upper() + a.abs_upper() / h
        for u, a in zip(rhs.entries(), (c * f).entries())
    ]
    good = all(x.is_finite() and x < b(str(r)) for x, r in zip(new, R))
    sl = b(0)
    if good:
        # Bound y' - v by a separate linear inclusion. The orbit tube
        # alone does not force the derivative to lie in the same box.
        rhs = d + W * vec(w + [b(0)]) * z
        rad = [b(str(r)) for r in R]
        for _ in range(10):
            err = (rhs + E * vec([b(0, r) for r in rad])).entries()
            if all(x.abs_upper() < r for x, r in zip(err, rad)):
                sl = err[-1].abs_upper()
                break
            rad = [(x.abs_upper() * b("1.2")).upper() for x in err]
        else:
            raise ArithmeticError("slope bound failed")
        assert sl < v[-1]
        assert v[-1] - sl > b("1e-8")
        assert all(x < b("0.91") * b(str(r)) for x, r in zip(new, R))

        assert verify_flights(Y, beta + z, word, s, direction) == 14
    return good, np.array([float(w) for w in new]), sl, Y


def certify(B0, B1, w):
    B = float(0.5 * (B0 + B1))
    h = max(b(B) - b(B0), b(B1) - b(B)) * b("1.01")
    y, beta = refine_proposal(w, B)
    f, j, g, _ = projected(y, beta, args)
    c = j.mid().inv().mid()
    v = (-c * g).mid().entries()
    R = np.array([max(abs(float(w)), 0.001) for w in v]) * float(h) * 1000
    R[-1] = max(R[-1], 1e5 * float(h))
    for _ in range(5):
        good, new, sl, Y = checkfit(y, beta, c, j, g, f, v, h, R)
        if good:
            return (y, beta, v, Y, R, float(max(new / R)), float(v[-1] - sl))
        if max(new) > 100:
            break
        R = new * 1.35
    raise ArithmeticError("tube too wide")


def point(B, w):
    y, beta = refine_proposal(w, B)
    Y = [q + b(0, "1e-33") for q in y]
    f, _, _, _ = projected(y, beta, args)
    _, j, _, _ = projected(Y, beta, args)
    C = j.mid().inv().mid()
    assert norm(C * f) / b("1e-33") + norm(identity(len(y)) - C * j) < 1
    return Y


def tasks():
    D, x = unpack(row)
    B = x[-1]
    b1 = 14.55460694100895273881
    d = np.array(SHIFT, float)

    def fun(w, b):
        D.params = BASE + w[-1] * d
        u = np.r_[w[:-1], b]
        f, j = augmented(D, u, D.lam, True)
        return f, np.column_stack([j[:, :-4], j[:, -3:] @ d]), j[:, -4]

    def solve(w, b):
        def g(w):
            f, j, _ = fun(w, b)
            return f, j

        r = root(g, w, jac=True, options={"xtol": 1e-11})
        f, j, q = fun(r.x, b)
        assert np.max(abs(f)) < 1e-6
        return r.x, np.linalg.solve(j, -q)

    grid = [B - 1e-8]
    while grid[-1] < b1 - 4e-13:
        gap = b1 - grid[-1]
        h = min(6e-5, 6e-6 + gap * 0.008, gap * 0.23)
        grid.append(min(grid[-1] + 2 * h, b1 - 4e-13))
    w = np.r_[x[:-1], 0]
    v = w * 0
    z = B
    todo = []
    for left, right in itertools.pairwise(grid):
        mid = (left + right) * 0.5
        w, v = solve(w + v * (mid - z), mid)
        z = mid
        todo.append((float(left), float(right), w.tolist()))
    return [
        (i, left, right, w, todo[max(0, i - 1)][2], i + 1 == len(todo))
        for i, (left, right, w) in enumerate(todo)
    ]


def check(task):
    i, left, right, w, prior, last = task
    y, beta, v, _, R, ratio, slope = certify(left, right, w)
    h = max(beta - b(left), b(right) - beta) * b("1.01")
    assert h > 0

    def inside(U, X):
        assert len(U) == len(y) and abs(X - beta) < h
        assert all(
            (T - L - Q * (X - beta)).abs_upper() < h * b(str(Z))
            for L, Q, T, Z in zip(y, v, U, R)
        )

    # Each join uses the identical seed, precision and beta for both tubes.
    U = point(left, prior)
    inside(U, b(left))
    if i == 0:
        assert U[-1] < 0
    V = point(right, w)
    inside(V, b(right))
    if last:
        # The inverse chart and this endpoint box enclose roots in a common
        # convex box on which the preconditioned Jacobian is close to identity.
        with ctx.workdps(130):
            p, q, b0 = anchor(row, args)
            dt = b(right) - b0
            assert dt < 0 and dt.abs_upper() < b("1e-12")
            U = [t + j * dt + b(0, 21000) * dt * dt for t, j in zip(p, q)]
            Z = [u.union(t) for u, t in zip(V, U)]
            _, J, _, _ = projected(Z, b(right), args)
            assert norm(identity(len(y)) - J.mid().inv().mid() * J) < 1

    def attach(p, a):
        with ctx.workdps(125):
            witness = []
            m = normalized(p, p.get("offsets", [0, 0, 0]), witness=witness)
            X = [
                u for A, c, p, start, stop, t, x0, flip in witness for u in [*p, t]
            ] + [b(a)]
            b0 = -witness[0][0][2, 1]
            if b(left) < b0 < b(right):
                inside(X, b0)
                return {"fraction": a, "chart": i, "beta": m["beta"]}
        raise ArithmeticError("wrong segment for marker")

    hits = []
    if i == 0:
        hits.append(attach(row, "0"))
    for a, base in zip(FRACTIONS, [14.55243451, 14.55421616, 14.55448687, 14.55460023]):
        if left < base < right:
            hits.append(attach(adaptive(row, SHIFT, a), a))
    return ratio, slope, hits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=argparse.FileType("r"))
    parser.add_argument("--jobs", type=int, default=1)
    cli = parser.parse_args()
    (seed,) = [r for r in json.load(cli.input) if r["id"] == "word14_23"]
    initialize(seed)
    fold = inverse(seed)
    todo = tasks()
    with mp.Pool(cli.jobs, initializer=initialize, initargs=(seed,)) as pool:
        results = list(pool.imap(check, todo))
    hits = [item for _, _, group in results for item in group]
    assert [p["fraction"] for p in hits] == ["0", *FRACTIONS]
    print(
        json.dumps(
            {
                "id": seed["id"],
                "direction": SHIFT,
                "segments": len(results),
                "first_beta": todo[0][1].hex(),
                "last_beta": todo[-1][2].hex(),
                "max_ratio_less_than": "0.91",
                "min_slope_greater_than": "1e-8",
                "peaks": 14,
                "markers": hits,
                "fold": fold,
            },
            indent=2,
        )
    )
