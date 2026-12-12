"""Certify a local overlap or gap width law near a double unit-margin event."""

import json

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from contrast import coordinate_box, vector
from validate import identity, parts
from width_arc import SEED, FlightChart, maxabs


def derivatives(A, t, As, v):
    """E=exp(At), E_v and E_j, E_{jv} for j = time, beta, a.

    As maps a variable index to its first and mixed A derivatives.
    The beta and a dependence is at most quadratic in this family.
    """
    B = A * t
    Av = sum((d * v[j] for j, (d, _) in As.items()), mat(3, 3))
    Bv = Av * t + A * v[-1]
    out = {}
    for j, (Aj, Ajv) in As.items():
        Bj = Aj * t
        Bjv = Ajv * t + Aj * v[-1]
        # Multiply 1 + e1*d1 + e2*d2 + e1*e2*d12 modulo e1^2, e2^2.
        L = mat(12, 12)
        for i, k, H in [
            (0, 0, B),
            (1, 1, B),
            (2, 2, B),
            (3, 3, B),
            (0, 1, Bj),
            (0, 2, Bv),
            (0, 3, Bjv),
            (1, 3, Bv),
            (2, 3, Bj),
        ]:
            for r in range(3):
                for c in range(3):
                    L[3 * i + r, 3 * k + c] = H[r, c]
        M = L.exp()
        E, Ej, Ev, Ejv = [
            mat(3, 3, [M[r, 3 * i + c] for r in range(3) for c in range(3)])
            for i in range(4)
        ]
        out[j] = (Ej, Ejv)
    out[-1] = (A * E, Av * E + A * Ev)
    return E, Ev, out


def jets(chart, p, tangent, mark):
    """F and the Schur margin, Jacobian J and directional derivative J'[tangent]."""
    n = chart.n
    a = chart.a
    s = chart.s
    da, dm0, dm1 = chart.d
    assert dm1.is_zero()
    B = n  # beta index
    H = n + 1  # a index
    J, Jv = [mat(n + 1, n + 2) for _ in range(2)]
    F = mat(n + 1, 1)
    P, Pv = identity(3), mat(3, 3)
    der = {}
    L, Lv = b(0), b(0)
    exponent = {}
    z = mat(3, 1)
    DB = mat([[0, 0, 0], [0, 0, 0], [0, -1, 0]])
    for i in range(n // 3):
        k = 3 * i
        nxt = (k + 3) % n
        flip = s if nxt == 0 else 1
        A, c, X, t = parts(p, chart.word, i, chart.field)
        V = parts(p, chart.word, (i + 1) % (n // 3), chart.field)[2] * flip
        side = chart.word[i // 2] if i % 2 == 0 else 0
        alpha = 9 + da * a
        m, dm = (-b(5) / 7, dm1) if side else (-b(8) / 7 + a * dm0, dm0)
        DA = mat([[-da * (1 + m) - alpha * dm, da, 0], [0] * 3, [0] * 3])
        DC = mat(3, 1, [-side * dm0 * b(7) / 2, 0, side * dm0 * b(7) / 2])
        DDA = mat(3, 3)
        DDA[0, 0] = -2 * da * dm * tangent[H]
        E, Ev, G = derivatives(
            A,
            t,
            {B: (DB, mat(3, 3)), H: (DA, DDA)},
            {B: tangent[B], H: tangent[H], -1: tangent[k + 2]},
        )
        G[k + 2] = G.pop(-1)
        w = X - c
        wv = mat(3, 1, [0, tangent[k], tangent[k + 1]]) - DC * tangent[H]
        f = E * w + c - V
        for r in range(3):
            F[k + r, 0] = f[r, 0]
            if r:
                J[k + r, nxt + r - 1] = -flip
            for u in (1, 2):
                J[k + r, k + u - 1] = E[r, u]
                Jv[k + r, k + u - 1] = Ev[r, u]
        for j, (Ej, Ejv) in G.items():
            dc = DC if j == H else z
            d = Ej * w + dc - E * dc
            dv = Ejv * w + Ej * wv - Ev * dc
            for r in range(3):
                J[k + r, j] = d[r, 0]
                Jv[k + r, j] = dv[r, 0]
        nd = {}
        o = mat(3, 3)
        for j in der.keys() | G.keys():
            d, dv = der.get(j, (o, o))
            Ej, Ejv = G.get(j, (o, o))
            nd[j] = (E * d + Ej * P, E * dv + Ev * d + Ej * Pv + Ejv * P)
        der = nd
        P, Pv = E * P, E * Pv + Ev * P
        L += A.trace() * t
        Lv += A.trace() * tangent[k + 2] + DA.trace() * t * tangent[H]
        exponent[k + 2] = (A.trace(), DA.trace() * tangent[H])
        l, lv = exponent.get(H, (b(0), b(0)))
        exponent[H] = (
            l + DA.trace() * t,
            lv + DA.trace() * tangent[k + 2] + DDA.trace() * t,
        )
    D = L.exp() * s
    F[n, 0] = 1 + D - mark * (s * P.trace() - 1)
    for j, (d, dv) in der.items():
        l, lv = exponent.get(j, (b(0), b(0)))
        J[n, j] = D * l - mark * s * d.trace()
        Jv[n, j] = D * (Lv * l + lv) - mark * s * dv.trace()
    return F, J, Jv, D


def system(y, m):
    N = (len(y) - 1) // 2  # X length
    chart = FlightChart(y[N])
    assert chart.n == N - 1
    v = y[N + 1 :] + [b(0)]
    f, J, H, D = jets(chart, y[:N], v, m)
    G = mat(len(y), 1)
    R = mat(len(y), len(y))
    w = J * vector(v)
    for i in range(N):
        G[i, 0] = f[i, 0]
        G[N + i, 0] = w[i, 0]
        for j in range(N + 1):
            R[i, j] = J[i, j]
            R[N + i, j] = H[i, j]
            if j < N:
                R[N + i, N + 1 + j] = J[i, j]
    G[2 * N, 0] = v[chart.k] - 1
    R[2 * N, N + 1 + chart.k] = 1
    return G, R, J, H, D


def onset(m, a0, t0, *, witness=None):
    ch = FlightChart(b(a0))
    x = ch.refine(SEED, b("3.04"))[0]
    x, _, _, C = ch.refine(x, b(t0))
    y = x + [ch.a] + (C * ch.unit).entries()
    for _ in range(15):
        f, J, *_ = system(y, m)
        C = J.mid().inv().mid()
        if maxabs(C * f) < b("1e-69"):
            break
        y = [x.mid() for x in (vector(y) - C * f).entries()]
    else:
        raise ArithmeticError("Newton failed")
    r = b("1e-52")
    Y = coordinate_box(y, [r] * len(y))
    _, R, J, H, D = system(Y, m)
    A = identity(len(Y)) - C * R
    eta = maxabs(C * f + A * vector([b(0, r)] * len(Y))) / r
    assert eta < 1
    N = ch.n + 1
    ch = FlightChart(Y[N])
    cnt = ch.audit(Y[:N])
    assert abs(D) < 1
    W = mat(
        N,
        N,
        [
            J[i, j] if i < ch.n else b(int(j == ch.k))
            for i in range(N)
            for j in range(N)
        ],
    )
    V = vector(Y[N + 1 :] + [b(0)])
    ra = vector([J[i, N] for i in range(ch.n)] + [b(0)])
    xa = W.solve(-ra)
    Xa = vector(xa.entries() + [b(1)])
    Q = J * Xa
    mu = Q[ch.n, 0]

    def mixed(U):
        g = H * U
        rhs = vector(g.entries()[:-1] + [b(0)])
        Y = W.solve(-rhs)
        f = J * vector(Y.entries() + [b(0)]) + g
        return Y[ch.n, 0], f[ch.n, 0]

    bTa, _ = mixed(Xa)
    bTT, Mtt = mixed(V)
    scale = Mtt / 2
    assert mu < 0 < scale
    if m == 1:
        assert V[ch.n, 0].contains(0) and bTT.contains(0)
        factor = bTa / mu
        coeff = b(4) / 3 * abs(factor) * (-mu) * (-mu / scale).sqrt()
    else:
        factor = V[ch.n, 0]
        coeff = 2 * abs(factor) * (-mu / scale).sqrt()
    assert coeff > 0
    # Compare predicted spacing against two separately enclosed neutral roots.
    # This check alone does not exclude other roots between them.
    a_ref = Y[N].mid().str(35, radius=False)
    checks = []
    for step in ("1e-4", "1e-6", "1e-8", "1e-10", "1e-12"):
        a = b(a_ref) + b(step)
        trial = FlightChart(a)
        delta = a - Y[N]
        dt = (-mu * delta / scale).sqrt()
        pred = coeff * delta.sqrt() * (delta if m == 1 else 1)
        ends = []
        for sign in (-1, 1):
            t = Y[ch.k] + sign * dt
            x = trial.refine(y[:N], t)[0]
            z = trial.enclose(x, m=m)
            assert abs(z[ch.k] - t) < dt / 2
            trial.audit(z)
            ends.append(z[-1])
        actual = abs(ends[1] - ends[0])
        assert actual > 0
        checks.append(
            {
                "step": step,
                "prediction": pred.str(16),
                "separation": actual.str(16),
                "relative_error": abs(pred / actual - 1).str(10),
            }
        )
    if witness is not None:
        witness.extend(Y[: N + 1])
    return {
        "a_ref": a_ref,
        "checks": checks,
        "mark": m,
        "a": Y[N].str(30),
        "T": Y[ch.k].str(30),
        "beta": Y[ch.n].str(30),
        "peaks": cnt["peaks"],
        "returns": cnt["returns"],
        "ratio": eta.upper().str(7),
        "margin_a": mu.str(22),
        "margin_TT": Mtt.str(22),
        "factor": factor.str(22),
        "exponent": "3/2" if m == 1 else "1/2",
        "coefficient": coeff.str(22),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.dps = 90
    print(
        json.dumps([onset(1, ".72136", "3.062"), onset(-1, ".72677", "3.02")], indent=2)
    )
