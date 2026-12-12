"""Taylor coefficients through degree two along the inserted branch."""

from flint import arb as b
from flint import arb_mat as mat
from insert import cap, lifted

from validate import parts


def multiply(X, Y):
    x, y, z = X
    a, c, d = Y
    return x * a, y * a + x * c, z * a + y * c + x * d


def exponential(M):
    """Exp of M[0]+s*M[1]+s^2*M[2] modulo s^3."""
    n = M[0].nrows()
    T = mat(3 * n, 3 * n)
    for k, H in enumerate(M):
        for offset in range(3 - k):
            for i in range(n):
                for j in range(n):
                    T[offset * n + i, (offset + k) * n + j] = H[i, j]
    E = T.exp()
    return tuple(
        mat(n, n, [E[i, j + k * n] for i in range(n) for j in range(n)])
        for k in range(3)
    )


def divided(B, U):
    M = []
    for A, dA in zip(multiply(B, U), B):
        V = mat(8, 8)
        for i in range(4):
            for j in range(4):
                V[i, j], V[i, j + 4] = A[i, j], dA[i, j]
        M.append(V)
    return tuple(
        mat(4, 4, [V[i, j + 4] for i in range(4) for j in range(4)])
        for V in exponential(M)
    )


def product(m):
    if len(m) == 1:
        return m[0]
    k = len(m) // 2
    return multiply(product(m[k:]), product(m[:k]))


def jets(W, word, field, idx, u, v, w):
    """Second shooting coefficient and first two derivatives of q."""
    # W(s) = W + v*s + w*s^2, u(s)=u+s.
    n = len(W) - 2
    db = mat(4, 4)
    db[2, 1] = -1
    generators = (db * v[-2], db * w[-2])
    U = (u, b(1), b(0))
    h = W[-1], v[-1], w[-1]
    matches = mat(n + 2, 1)
    matrices = []
    traces = [b(0), b(0), b(0)]

    def flow(A, time):
        for i, dt in enumerate(time):
            traces[i] += A[0].trace() * dt
        E = exponential(multiply(A, time))
        matrices.append(tuple(map(cap, E)))
        return E

    for i in range(2 * len(word)):
        k = 3 * i
        A, c, X, T = parts(W[:-1], word, i, field)
        C = (lifted(A, c), *generators)
        time = (T, v[k + 2], w[k + 2])
        start = (
            mat(4, 1, [*X.entries(), 1]),
            mat([[0], [v[k]], [v[k + 1]], [0]]),
            mat([[0], [w[k]], [w[k + 1]], [0]]),
        )
        if i != idx:
            end = multiply(flow(C, time), start)
        else:
            B = (lifted(*field(W[-2], 0)), *generators)
            left = tuple(p - t / 2 for p, t in zip(h, U))
            right = tuple(g - p - t / 2 for g, p, t in zip(time, h, U))
            x = multiply(flow(C, left), start)
            y = multiply(flow(B, U), x)
            end = multiply(flow(C, right), y)
            matches[n, 0] = x[2][0, 0]
            matches[n + 1, 0] = multiply(divided(B, U), x)[2][0, 0]
        for j in range(3):
            matches[k + j, 0] = end[2][j, 0] - (w[(k + 3) % n + j - 1] if j else 0)

    tau, dt, ddt = [A.trace() for A in product(matrices)]
    D = traces[0].exp()
    dD = D * traces[1]
    ddD = D * (traces[2] + traces[1] ** 2 / 2)
    q = (tau - 1) / (1 + D)
    dQ = (dt - q * dD) / (1 + D)
    ddQ = (ddt - q * ddD - dQ * dD) / (1 + D)
    return matches, dQ, 2 * ddQ


def certify(W, word, field, idx, u, J, fu, negative_slope, gap, beta_second_at_zero):
    """Bound the unique q minimum and both crossings of the target level."""
    v = J.solve(-fu).entries()
    res = jets(W, word, field, idx, u, v, [b(0)] * len(v))[0]
    w = J.solve(-res).entries()
    f2, _, ddq = jets(W, word, field, idx, u, v, w)
    assert all(f.contains(0) for f in f2.entries())
    ddb = 2 * w[-2]
    assert ddb < 0 and ddq > 0 and ddb.overlaps(beta_second_at_zero)
    a = negative_slope
    assert a > 0 and gap > 0
    disc = a**2 - 2 * gap * ddq
    assert disc > 0
    # Mean value and Taylor enclosures for the extremum and the roots.
    lo = (a - disc.sqrt()) / ddq
    hi = (a + disc.sqrt()) / ddq
    turn = a / ddq
    assert 0 < lo < turn < hi < b("6e-28")
    assert -a + ddq * b("6e-28") > 0
    minimum = -a * turn + ddq * turn**2 / 2
    assert minimum < -gap
    return {
        "q_second": ddq.str(18),
        "beta_second": ddb.str(18),
        "q_slope_at_zero": (-a).str(20),
        "minimum_u": turn.str(18),
        "minimum_q_change": minimum.str(18),
        "minimum_beta_offset": (ddb * turn**2 / 2).str(18),
        "level_u": [t.str(18) for t in (lo, hi)],
        "level_beta_offsets": [(ddb * t**2 / 2).str(18) for t in (lo, hi)],
    }
