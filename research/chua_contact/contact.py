"""Outward-rounded state and first derivative boxes across arbitrary contacts.

Coordinates: x, y, z, alpha, beta, h0, h1, t. Use python-flint 0.9.0.
The mixed-slab bound works without locating contact times.
"""

import argparse
import json
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx


def field(X, p):
    alpha, beta, h0, h1 = p
    x, y, z = X
    c = x.min(1).max(-1)
    outer = (x + 1).min(0) + (x - 1).max(0)
    return [alpha * y - h0 * c - h1 * outer, x - y + z, -beta * y]


def cap(X, p, dt):
    """Enclose the whole step using the speed at the start and Gronwall."""
    f = field(X, p)
    span = b(0).union(dt)
    r = max(u.abs_upper() for u in f) * abs(dt) * (15 * abs(dt)).exp()
    T = [x + b(0, r) for x in X]
    for _ in range(3):
        T = [x + span * y for x, y in zip(X, field(T, p))]
    return T


def mode(T):
    if T[0] > 1:
        return 1
    if T[0] < -1:
        return -1
    if abs(T[0]) < 1:
        return 0
    return None


def pure(p, dt, region):
    """Affine propagator and four Frechet derivatives, for one certified piece."""
    alpha, beta, h0, h1 = p
    h = h1 if region else h0
    A = mat(
        [
            [-h, alpha, 0, (h1 - h0) * region],
            [1, -1, 1, 0],
            [0, -beta, 0, 0],
            [0, 0, 0, 0],
        ]
    )
    J = []
    for r in range(4):
        M = mat(8, 8)
        for i in range(4):
            for j in range(4):
                M[i, j] = M[i + 4, j + 4] = A[i, j]
        if r == 0:
            M[0, 5] = 1
        elif r == 1:
            M[2, 5] = -1
        elif r == 2:
            M[0, 4], M[0, 7] = int(region != 0) - 1, -region
        else:
            M[0, 4], M[0, 7] = -int(region != 0), region
        E = (M * dt).exp()
        J.append(mat(3, 4, [E[i, j + 4] for i in range(3) for j in range(4)]))
    return mat(3, 4, [E[i, j] for i in range(3) for j in range(4)]), J


def affine_step(X, propagation):
    E, J = propagation
    U = mat(3, 3, [E[i, j] for i in range(3) for j in range(3)])
    z = mat(4, 1, [*X, 1])
    responses = [(g * z).entries() for g in J]
    V = mat(3, 4, [responses[j][i] for i in range(3) for j in range(4)])
    return (E * z).entries(), U, V


def mixed_step(X, p, dt, T):
    """Enclose the integral and its variational equation without a flight list."""
    alpha, beta, h0, h1 = p
    x, y, _ = T
    A = mat([[-h0.union(h1), alpha, 0], [1, -1, 1], [0, -beta, 0]])
    B = mat(3, 4)
    B[0, 0] = y
    B[2, 1] = -y
    B[0, 2] = -x.min(1).max(-1)
    B[0, 3] = -((x + 1).min(0) + (x - 1).max(0))
    y2 = (A * mat(3, 1, field(T, p))).entries()
    result = [u + dt * v + dt * dt * w / 2 for u, v, w in zip(X, field(X, p), y2)]
    a = 15 * abs(dt)
    rem = a * a * a.exp() / 2
    r = b(0, rem)
    s = b(0, rem * (x.abs_upper() + y.abs_upper()) / 15)
    U = mat(
        3, 3, [b(int(i == j)) + dt * A[i, j] + r for i in range(3) for j in range(3)]
    )
    V = mat(3, 4, [dt * v + s for v in B.entries()])
    return result, U, V


def enclose(state, parameters, duration, steps):
    """Return (final state, 3 x 8 Jacobian, # unresolved-mode time slabs).

    Pass rational strings or arb enclosures. The time argument can be signed.
    """
    if not isinstance(steps, int) or steps <= 0:
        raise ValueError("use a positive integer step count")
    X = list(map(b, state))
    p = list(map(b, parameters))
    t = b(duration)
    if len(X) != 3 or len(p) != 4 or not all(v.is_finite() for v in [*X, *p, t]):
        raise ValueError(
            "three finite state coordinates, four parameters and a time required"
        )
    if not all(
        lo <= v <= hi for v, (lo, hi) in zip(p, [(8, 10), (13, 15), (-1.5, -1), (2, 3)])
    ):
        raise ValueError("parameter interval outside proof box")
    dt = t / steps
    J = mat(3, 7, [int(i == j) for i in range(3) for j in range(7)])
    uncertain = 0
    cache = {}
    for _ in range(steps):
        T = cap(X, p, dt)
        region = mode(T)
        if region is None:
            uncertain += 1
            X, U, V = mixed_step(X, p, dt, T)
        else:
            if region not in cache:
                cache[region] = pure(p, dt, region)
            X, U, V = affine_step(X, cache[region])
        J = U * J
        for i in range(3):
            for j in range(4):
                J[i, j + 3] += V[i, j]
    f = field(X, p)
    D = mat(3, 8, [J[i, j] if j < 7 else f[i] for i in range(3) for j in range(8)])
    if not all(v.is_finite() for v in X + D.entries()):
        raise ArithmeticError("nonfinite enclosure, refine steps or split inputs")
    return X, D, uncertain


def width(values):
    return 2 * max(v.rad() for v in values)


def demo():
    """Forward from a contact, with uncertainty in all states and parameters."""
    readings = []
    p = [b(9), b(100) / 7, -b(9) / 7, b(18) / 7]
    T = b(1) / 100
    e = b(0, "1e-15")
    for name, z in [("quadratic", -b(1)), ("cubic", -b(8) / 7)]:
        X = [b(1), -b(1) / 7, z]
        for n in (16, 64, 256, 1024):
            Y, D, count = enclose([x + e for x in X], [v + e for v in p], T + e, n)
            flow = mat(3, 3, [D[i, j] for i in range(3) for j in range(3)])
            if not (flow.det() > 0):
                raise ArithmeticError("singular enclosure")
            readings.append(
                {
                    "contact": name,
                    "steps": n,
                    "mixed": count,
                    "state_width": width(Y).upper().str(8),
                    "derivative_width": width(D.entries()).upper().str(8),
                    "determinant": flow.det().str(15),
                }
            )
    return readings


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    with ctx.workdps(80):
        result = json.dumps(demo(), indent=2) + "\n"
    if opt.out:
        opt.out.write_text(result)
    else:
        print(result, end="")
