"""Construct floating-point starting values for symmetric orbit continuation.

Nothing here certifies an orbit. At fixed flight duration, beta is an unknown.
The last diagonal entry of the inverse bordered matrix vanishes at neutrality.
"""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from lift import solve
from model import words

C0 = np.array([9.0, -9 / 7, 18 / 7])
CO = np.array([9.0075, -1.285, 2.575])
SW = np.array([0.0075, 0.015, 0.005])


def init(base, word):
    row = solve(word, base)
    return np.r_[
        np.array(
            [
                [float(y), float(z), float(t)]
                for (_, y, z), t in zip(row["states"], row["t"], strict=True)
            ]
        ).flatten(),
        float(row["beta"]),
    ]


def modal(p, X, k, T, flip=1):
    """Signed closure. For flip=-1 change only the variation at the seam."""
    a, h, k1 = p
    B = X[-1]
    n = len(X) - 1
    fs = np.empty(n + 1)
    J = np.zeros((n + 1, n + 1))
    seam = (-1) ** (n // 12)
    for out in (False, True):
        H = k1 if out else h
        A = np.array([[-H, a, 0.0], [1.0, -1.0, 1.0], [0.0, -B, 0.0]])
        rr = np.linalg.eigvals(A)
        r = rr[abs(rr.imag) < 1e-12][0].real
        s = -(1 + H + r) / 2
        w = np.sqrt(-H * B / r - s * s)
        c0 = 1 - h / k1 if out else 0
        i = np.arange(int(not out), n // 3, 2)
        l = 3 * i
        j = (l + 3) % n
        t = X[l + 2]
        side = (-1) ** (l // 12)
        c = c0 * side
        for ix, r0 in enumerate((r, s + 1j * w)):
            L = r0 + H
            q = L / r0
            db = -L / (r0 * r0 + r0 + B + (r0 + H) * (2 * r0 + 1) - a)
            dq = -H * db / (r0 * r0)
            e = 1 if r0.real < 0 else -1
            u, v = (l, j) if e == 1 else (j, l)
            su = np.where((u == 0) & (j == 0), seam, 1)
            sv = np.where((v == 0) & (j == 0), seam, 1)
            xx = su * ((-1) ** (u // 12) + L * X[u] + q * X[u + 1]) + c * (q - 1)
            yy = sv * ((-1) ** (v // 12) + L * X[v] + q * X[v + 1]) + c * (q - 1)
            E = np.exp(e * r0 * t)
            z = E * xx - yy
            dx = su * (db * X[u] + dq * X[u + 1]) + c * dq
            dy = sv * (db * X[v] + dq * X[v + 1]) + c * dq
            su = su * np.where((u == 0) & (j == 0), flip, 1)
            sv = sv * np.where((v == 0) & (j == 0), flip, 1)
            row = [
                (u, su * E * L),
                (u + 1, su * E * q),
                (v, -sv * L),
                (v + 1, -sv * q),
                (l + 2, e * E * r0 * xx),
                (n, E * (dx + e * db * t * xx) - dy),
            ]
            for ofs, key in enumerate(["real", "imag"] if ix else ["real"]):
                pos = l + ix + ofs
                fs[pos] = getattr(z, key)
                for col, val in row:
                    J[pos, col] = getattr(val, key)
    fs[n] = X[k] - T
    J[n, k] = 1
    return fs, J


def sol(p, x, k, T):
    x = x.copy()
    for _ in range(12):
        f, J = modal(p, x, k, T)
        u = np.linalg.solve(J, f)
        x -= u
        if abs(u).max() < 1.0e-9:
            break
    else:
        raise ArithmeticError("shooting iteration failed")
    C = np.linalg.inv(J)
    return x, J, C


def turn(p, x, k, T, flip):
    for _ in range(20):
        y, _, Cp = sol(p, x, k, T)
        C = np.linalg.inv(modal(p, y, k, T, flip)[1]) if flip < 0 else Cp
        t = 1.0e-6
        B = (
            modal(p, y + t * Cp[:, -1], k, T, flip)[1]
            - modal(p, y - t * Cp[:, -1], k, T, flip)[1]
        ) / (2 * t)
        d = -C[-1, :] @ B @ C[:, -1]
        dt = -C[-1, -1] / d
        T += dt
        x = y + Cp[:, -1] * dt
        if abs(dt) < 1.0e-9:
            break
    else:
        raise ArithmeticError("neutral solve failed")
    return x, d


def centerwindow(base, word, marker=None):
    """Choose the time coordinate most sensitive to beta at the marker."""
    x = init(base, word) if marker is None else marker
    E = modal(C0, x, 2, x[2])[1]
    t = np.linalg.solve(E[:-1, :-1], E[:-1, -1])
    # max absolute flight duration
    k = 2 + 3 * np.argmax(abs(t[2::3]))
    u, du = turn(C0, x, k, x[k], -1)
    v, dv = turn(C0, x, k, x[k], 1)
    z = (u + v) * 0.5
    return k, x, z, du, dv, u, v


corners = np.array(list(product([-1, 1], repeat=3)))


def follow(z, k, p, span):
    for nsteps in (1, 4, 16, 64, 256):
        try:
            a = b = z
            previous = span
            for i in range(1, nsteps + 1):
                q = C0 + (p - C0) * i / nsteps
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    a = turn(q, a, k, a[k], -1)[0]
                    b = turn(q, b, k, b[k], 1)[0]
                current = b[k] - a[k]
                if not 0.25 < current / previous < 4:
                    raise ArithmeticError("possible jump to a different root")
                previous = current
            return a, b
        except (ArithmeticError, np.linalg.LinAlgError):
            pass
    raise ArithmeticError("corner failed")


def generate(name, folder):
    """Fit the midpoint at eight corners. Derivatives only initialize the solver."""
    base, word = name.split("_")
    if base not in ("S08", "S11", "E05") or len(word) % 2 == 0:
        raise ValueError("use an odd critical word on S08, S11 or E05")
    return fit_chart(name, folder)


def fit_chart(name, folder, marker=None, *, width_floor=0.0005, scale=1.6):
    """Fit either a direct-return or a signed half-return continuation."""
    base, _, word = name.partition("_")
    word = word or "C"
    k, _, z, _, _, u, v = centerwindow(base, word, marker)
    pairs = [follow(z, k, CO + SW * s, v[k] - u[k]) for s in corners]
    times = np.array([[a[k], b[k]] for a, b in pairs])
    basis = np.c_[np.ones(8), corners]
    c = basis.T @ times.mean(axis=1) / 8
    residual = np.max(np.abs(times - (basis @ c)[:, None]))
    width = max(width_floor, scale * residual)
    H = np.copysign(width, v[k] - u[k])
    coef = np.r_[c, H]
    center = np.mean(follow(z, k, CO, v[k] - u[k]), axis=0)
    X = sol(CO, center, k, c[0])[0]

    def run(s):
        return sol(CO + SW * s[:3], X, k, c[0] + coef[1:] @ s)[0]

    eps = 1e-4
    M = np.column_stack([(run(s) - run(-s)) / (2 * eps) for s in np.eye(4) * eps])
    with (folder / (name + ".seed")).open("w") as f:
        print(len(X), k, file=f)
        for row in (coef, X, *M):
            print(*(format(t, ".17g") for t in row), file=f)
    return name, H, smallest_span(times)


def smallest_span(times):
    return min(abs(times[:, 1] - times[:, 0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+")
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    names = args.id or [
        b + "_" + w for b in ("S08", "S11", "E05") for n in (5, 7, 9) for w in words(n)
    ]
    with ProcessPoolExecutor(args.jobs) as pool:
        for record in pool.map(partial(generate, folder=args.folder), names):
            print(*record, flush=True)
