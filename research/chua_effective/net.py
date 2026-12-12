"""Sizes and reference rational sweep for positive Schur margins in Chua's circuit.

The CLI reports costs symbolically. The exhaustive generator is deliberately
impractical. The companion proof explains the separate component algorithm.
"""

import argparse
import json
from fractions import Fraction as F
from math import ceil
from operator import index

BOX = (
    (F(9), F("9.015")),
    (F(14), F("14.7")),
    (F("-1.30"), F("-1.27")),
    (F("2.57"), F("2.58")),
)
SECTIONS = 3 * (206 * 256 + 1)


def estimate(Q, bits=1, controls=4):
    """Integer exponents for delta = 2^(-bits). No giant powers are evaluated."""
    Q, bits, controls = map(index, (Q, bits, controls))
    if Q < 1 or bits < 0 or not 0 <= controls <= 4:
        raise ValueError("positive Q, nonnegative bits and 0 to 4 controls required")
    H = 14000 * Q
    b = 10 + 3 * H + bits
    h = 4 * b + 6
    factor = SECTIONS * 5900 * Q * 1648**2
    return {
        "J_max": Q,
        "varying_controls": controls,
        "margin_exponent_base_2": -bits,
        "dependent_radius_exponent_base_2": -3 * b,
        "parameter_radius_exponent_base_2": -4 * b,
        "packing_upper_bound": f"{factor} * 2^{2 * H + (6 + 4 * controls) * b}",
        "cell_bound": f"{SECTIONS * 206**2 * 59 * Q} * 2^{(3 + controls) * h}",
        "euler_steps_per_cell": f"{59 * Q} * 2^{3 * (H + h)}",
    }


def intervals(a, b, side):
    n = max(1, ceil((b - a) / side))
    for k in range(n):
        yield (a + k * side + min(b, a + (k + 1) * side)) / 2


def grid(box, side):
    if not box:
        yield ()
        return
    for v in intervals(*box[0], side):
        for rest in grid(box[1:], side):
            yield (v, *rest)


def field(X, p):
    x, y, z = X
    alpha, beta, h0, h1 = p
    c = min(1, max(-1, x))
    return (alpha * y - h0 * c - h1 * (x - c), x - y + z, -beta * y)


def euler(X, p, T, steps):
    """Return exact Euler samples for the state and initial-state derivative."""
    steps = index(steps)
    if steps < 1 or T <= 0:
        raise ValueError("positive duration and step count required")
    X = tuple(map(F, X))
    p = tuple(map(F, p))
    alpha, beta, h0, h1 = p
    dt = F(T) / steps
    M = [[F(int(i == k)) for k in range(3)] for i in range(3)]
    for _ in range(steps):
        h = h0 if abs(X[0]) <= 1 else h1
        X = tuple(x + dt * v for x, v in zip(X, field(X, p), strict=True))
        M = [
            [u + dt * (-h * u + alpha * v) for u, v, w in zip(*M)],
            [v + dt * (u - v + w) for u, v, w in zip(*M)],
            [w - dt * beta * v for u, v, w in zip(*M)],
        ]
    return X, M


def cofactor(M, i, j):
    a, b = (i + 1) % 3, (i + 2) % 3
    c, d = (j + 1) % 3, (j + 2) % 3
    return M[a][c] * M[b][d] - M[a][d] * M[b][c]


def determinant(M):
    return sum(M[0][j] * cofactor(M, 0, j) for j in range(3))


def inverse_bound(M, limit):
    adj_norm = max(sum(abs(cofactor(M, i, j)) for i in range(3)) for j in range(3))
    det = abs(determinant(M))
    return det > 0 and adj_norm <= limit * det


def passes(X, p, axis, Y, M, H, h, delta):
    """Center tests, valid for the Euler resolution and domains in sweep()."""
    if abs(field(X, p)[axis]) <= F(1, 8):
        return False
    if max(abs(x - y) for x, y in zip(X, Y, strict=True)) + h > 2 * H * h:
        return False
    D = determinant(M)
    trace = sum(M[i][i] for i in range(3)) - 1
    if min(1 - D, 1 + D - abs(trace)) <= 3 * delta / 4:
        return False
    f = field(Y, p)
    A = [
        [M[i][j] - int(i == j) for j in range(3) if j != axis] + [f[i]]
        for i in range(3)
    ]
    return inverse_bound(A, 64 * H**2 / delta)


def sweep(Q, bits=1, fixed=(None,) * 4):
    """Stream all accepted chart centers. None means a free control.

    The mathematical guarantee of coverage requires the *entire* sweep.
    It covers robust witnesses and can include extra anchors and repetitions.
    """
    sizes = estimate(Q, bits)
    if len(fixed) != 4:
        raise ValueError("expected four control slots")
    pbox = []
    for value, (low, high) in zip(fixed, BOX, strict=True):
        if value is None:
            pbox.append((low, high))
        elif low <= F(value) <= high:
            pbox.append((F(value), F(value)))
        else:
            raise ValueError("fixed control outside atlas box")
    H = 1 << (14000 * Q)
    h = F(1, 1 << (6 - sizes["parameter_radius_exponent_base_2"]))
    delta = F(1, 1 << bits)
    steps = 59 * Q * int(H / h) ** 3
    box = [(F(-103), F(103))] * 2 + pbox + [(F(1, 8), F(59 * Q))]
    for axis in range(3):
        for level in range(-103 * 256, 103 * 256 + 1):
            for u, v, *p, T in grid(box, h):
                X = [u, v]
                X.insert(axis, F(level, 256))
                Y, M = euler(X, p, T, steps)
                if passes(X, p, axis, Y, M, H, h, delta):
                    yield axis, tuple(X), tuple(p), T


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("Q", type=int)
    parser.add_argument("--bits", type=int, default=1, help="minus log2 of the margin")
    parser.add_argument("--controls", type=int, default=4, help="free control count")
    args = parser.parse_args()
    print(json.dumps(estimate(args.Q, args.bits, args.controls), indent=2))
