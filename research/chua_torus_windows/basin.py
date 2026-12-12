"""Initial conditions provably converging to the alternating Chua cycles."""

import math

from flint import arb as b
from flint import arb_mat as mat


def norm(A):
    return max(
        sum(A[j, k].abs_upper() for k in range(A.ncols())).upper()
        for j in range(A.nrows())
    )


def field(r, beta):
    return mat([[b(-18 if r else 9) / 7, 9, 0], [1, -1, 1], [0, -beta, 0]]), mat(
        [[b(3) / 2 * r], [0], [-b(3) / 2 * r]]
    )


def local(row, X, h):
    """Enclose all event-time and endpoint Jacobians in a tube."""
    P = []
    n = len(X) - 1
    for k in range(0, n, 3):
        i = k // 3
        j = (k + 3) % n
        A, c = field(row["regions"][i], X[-1])
        target = mat(
            [
                [row["states"][(i + 1) % (n // 3)][0]],
                [X[j] + b(0, h)],
                [X[j + 1] + b(0, h)],
            ]
        )
        vel = A * (target - c)
        den = vel[0, 0]
        assert not den.contains(0)
        t = X[k + 2]
        E = (A * t).exp() + A * (A * (t + b(0, h))).exp() * b(0, h)
        dt = mat(1, 2, [-E[0, r + 1] / den for r in range(2)])
        M = mat(
            2,
            2,
            [
                E[l + 1, r + 1] + vel[l + 1, 0] * dt[0, r]
                for l in range(2)
                for r in range(2)
            ],
        )
        P.append((M, dt))
    return P


def prefixes(P):
    parts = []

    def compressed():
        acc = mat([[1, 0], [0, 1]])
        for _, v in parts:
            acc = v * acc
        return acc

    yield compressed()
    for M, dt in P:
        size = 1
        val = M
        while parts and parts[-1][0] == size:
            val = val * parts.pop()[1]
            size *= 2
        parts.append((size, val))
        yield compressed()


def assess(row, X, h):
    P = local(row, X, h)
    nominal = [(p.mid(), dt.mid()) for p, dt in P]
    M = list(prefixes(nominal))[-1]
    i = max((0, 1), key=lambda j: float(abs(M[j, 1 - j])))
    S = mat([[1 - i, i], [4 * M[i, 0].mid(), 4 * M[i, 1].mid()]])
    C = S.inv()
    bound = b(2)
    ball = mat(2, 2, [b(0, bound)] * 4)
    worst = b(0)
    # Error from each past flight uses the nominal transfer on the
    # whole intervening segment, keeping its expanding direction.
    from functools import lru_cache

    @lru_cache(None)
    def product(left, right):
        if left == right:
            return mat([[1, 0], [0, 1]])
        if right - left == 1:
            return nominal[left][0]
        mid = (left + right) // 2
        return product(mid, right) * product(left, mid)

    for k in range(len(P) + 1):
        Z = product(0, k) * C
        for j in range(k):
            Z += product(j + 1, k) * (P[j][0] - nominal[j][0]) * ball
        worst = max(worst, norm(Z))
        if k < len(P):
            worst = max(worst, norm(P[k][1] * Z))
    product.cache_clear()
    tail = [
        x.transpose()
        for x in prefixes([(p.transpose(), dt) for p, dt in reversed(nominal)])
    ]
    q = norm(S * M * C)
    for (p, _), (p0, _), t in zip(P, nominal, reversed(tail[:-1])):
        q += bound * norm(S * t * (p - p0))
    return q, worst, norm(S)


def state_radius(row, X, record, physical):
    """Fixed-beta allowable offsets of y,z at x=1 from the printed point."""
    h = b(10) ** (-8 - len(X) // 100)
    physical(row, [x + b(0, h) for x in X[:-1]] + [X[-1]])
    q, prefix, S = assess(row, X, h)
    assert q < b(".75") and prefix < 2, ("tube failed", q, prefix)
    level = math.ceil(-math.log10(float(h / (3 * S))))
    result = "1e-" + str(level)
    err = max((b(record[k]) - X[i]).abs_upper() for i, k in enumerate(["y", "z"]))
    assert S * (err + b(result)) < h / 2
    return result
