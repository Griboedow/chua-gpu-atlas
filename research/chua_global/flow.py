"""A convergent interval oracle for the uncut Chua flow, in (X, p, T) order.

The rational backend is deliberately elementary. Its error bounds grow
exponentially with the time horizon. The local backend uses tighter Arb
slabs and can keep working without locating any switching times.
"""

import math
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import fmpq as Q

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_contact"))
from contact import affine_step, cap, field, mixed_step, mode, pure


def adaptive(state, p, t, depth):
    """Bisect slabs where switching is possible, using both modes at the limit."""
    if not all(
        lo <= v <= hi for v, (lo, hi) in zip(p, [(8, 10), (13, 15), (-1.5, -1), (2, 3)])
    ):
        raise ValueError("outside the flow box")
    X = state
    J = mat(3, 7, [int(i == j) for i in range(3) for j in range(7)])
    todo = [0]
    cache = {}
    slabs = 0
    while todo:
        k = todo.pop()
        dt = t / 2**k
        T = cap(X, p, dt)
        region = mode(T)
        if region is None:
            if k < depth and (dt > b(1) / 20 or dt > max(x.rad() for x in X)):
                todo.extend([k + 1, k + 1])
                continue
            X, U, V = mixed_step(X, p, dt, T)
        else:
            if (k, region) not in cache:
                cache[k, region] = pure(p, dt, region)
            X, U, V = affine_step(X, cache[k, region])
        J = U * J
        for i in range(3):
            for j in range(4):
                J[i, j + 3] += V[i, j]
        slabs += 1
        if slabs > 20000 or not all(v.is_finite() for v in X + J.entries()):
            raise ArithmeticError("subdivision budget exhausted")
    g = field(X, p)
    D = mat(3, 8, [J[i, k] if k < 7 else g[i] for i in range(3) for k in range(8)])
    return X, D


PARAMETERS = ((9, "9.015"), (14, "14.7"), ("-1.30", "-1.27"), ("2.57", "2.58"))


def exact_euler(center, rad, steps):
    """Enclose on a common rational input cube with a positive time range.

    Adapt the derivative modulus in results/chua-contact/README.md to a
    variable final time. Exact rational Euler samples, rounded error bounds.
    """
    t = center[7]
    duration = t + rad
    if rad < 0 or t <= rad or steps < 1:
        raise ValueError("invalid input domain")
    x = list(center[:3])
    a, beta, h0, h1 = center[3:7]
    for v, (lo, hi) in zip(center[3:7], [(8, 10), (13, 15), (-1.5, -1), (2, 3)]):
        if not (b(v) - b(rad) > lo and b(v) + b(rad) < hi):
            raise ValueError("cube exceeds the flow domain")
    dt = t / steps
    J = [[Q(i == k) for k in range(7)] for i in range(3)]
    for _ in range(steps):
        u, y, z = x
        c = max(Q(-1), min(u, Q(1)))
        h = h0 if abs(u) <= 1 else h1
        g = (a * y - h0 * c - h1 * (u - c), u - y + z, -beta * y)
        x = [v + dt * w for v, w in zip(x, g)]
        DJ = [
            [-h * i + a * j for i, j in zip(*J[:2])],
            [i - j + k for i, j, k in zip(*J)],
            [-beta * j for j in J[1]],
        ]
        DJ[0][3] += y
        DJ[0][5] -= c
        DJ[0][6] -= u - c
        DJ[2][4] -= y
        J = [[i + dt * j for i, j in zip(r, s)] for r, s in zip(J, DJ)]
    T = b(duration)
    d = b(rad)
    E = b(3) ** math.ceil(15 * duration)
    R = E * (1 + d + b(max(abs(v) for v in center[:3])))
    G = E * (1 + 2 * R * T)
    N = math.ceil(6 * duration)

    def occupancy(e):
        return T.min(18 * N * e.root(3))

    eta = 15 * R * b(dt) * E
    state_error = eta + G * d + 15 * R * d
    derivative_error = (
        E * (15 * T * b(dt) * (15 * G + 2 * R) + 5 * G * occupancy(eta) + 2 * T * eta)
        + E * (4 * T * G * d + 5 * G * occupancy(G * d))
        + (15 * G + 2 * R) * d
    )
    Z = [b(v) + b(0, state_error) for v in x]
    g = field(Z, [b(v) + b(0, d) for v in center[3:7]])
    D = mat(
        3,
        8,
        [
            b(J[i][k]) + b(0, derivative_error) if k < 7 else g[i]
            for i in range(3)
            for k in range(8)
        ],
    )
    return Z, D


def shot(center, radius, steps, rational=False):
    """Fixed point residual, derivative, det(M-I), and Schur margins."""
    r = max(radius)
    if rational:
        Z, D = exact_euler(center, r, steps)
        w = [b(v) + b(0, b(r)) for v in center]
    else:
        w = [b(v) + b(0, b(e)) for v, e in zip(center, radius)]
        Z, D = adaptive(w[:3], w[3:7], w[7], steps)
    M = mat(3, 3, [D[i, k] for i in range(3) for k in range(3)])
    tr = M.trace() - 1
    det = M.det()
    for i in range(3):
        D[i, i] -= 1
        M[i, i] -= 1
    F = mat(3, 1, [Z[i] - w[i] for i in range(3)])
    return F, D, M.det(), (1 / w[7], 1 - det, 1 + tr + det, 1 - tr + det)
