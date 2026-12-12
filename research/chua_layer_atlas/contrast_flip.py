"""Interval continuation to a doubled orbit's coalescing endpoint (K10).

The ordinary q chart becomes singular as the two halves coincide.  Use
their mean and a normalized difference, and parameterize by the square
of half the difference between the last two corresponding flight times.
See results/chua-contrast/README.md for the argument.
"""

import argparse
import json
from math import factorial
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from accuracy import upper
from contrast import (
    coordinate_box,
    enclose_at,
    frechet,
    inside,
    projected,
    proof_cell,
    refine,
    slope,
    vector,
    weighted,
)
from flight_bounds import verify_flights
from peak_windows import expand
from validate import data, identity, parts


def split(x):
    m = (len(x) - 1) // 2
    a = (x[m - 1] - x[2 * m - 1]) / 2
    left, right = x[:m], x[m:-1]
    return (
        [(u + v) / 2 for u, v in zip(left, right)]
        + [(u - v) / (2 * a) for u, v in zip(left, right)]
        + [x[-1]],
        a * a,
    )


def join(x, a):
    m = (len(x) - 1) // 2
    return [u + s * a * v for s in (1, -1) for u, v in zip(x[:m], x[m:-1])] + [x[-1]]


def pair_exp(A, t, r, d):
    """Even and odd parts H,L of exp(A(t+a*r))=H+aL, d=a².

    Includes partial derivatives with respect to beta and d.
    """
    B = mat(6, 6)
    for i in range(3):
        for j in range(3):
            B[i, j] = B[i + 3, j + 3] = A[i, j]
    B[2, 4] = -1
    I = identity(6)
    M = B * r
    S = M * M
    R = S * d
    assert all(sum(abs(R[i, j]) for j in range(6)) < b(1) / 100 for i in range(6))
    # T=sum R^k/(2k)!, W=sum R^k/(2k+1)!, Z=W'.  For k>=16 the
    # norm of each term is bounded by k * (0.01)^(k-1)/(2k)!.
    n = 15
    rad = 2 * b(n + 1) / (100**n * factorial(2 * n + 2))
    tail = mat(6, 6, [b(0, rad)] * 36)
    T = W = Z = mat(6, 6)
    for k in range(n, 0, -1):
        a = I / factorial(2 * k + 1)
        T = T * R + a * (2 * k + 1)
        W = W * R + a
        Z = Z * R + a * k
    T = T * R + I + tail
    W = W * R + I + tail
    Z = Z + tail

    def block(X, k=0):
        return mat(3, 3, [X[i, j + k] for i in range(3) for j in range(3)])

    E, Eb = frechet(A, t)
    A0 = mat(A)
    A0[2, 1] = A[2, 1].mid()
    E0 = (A0 * t.mid()).exp()
    E = E0 + (A * E) * (t - t.mid()) + Eb * (A[2, 1].mid() - A[2, 1])
    U = M * W
    H, L = E * block(T), E * block(U)
    Hb = Eb * block(T) + E * block(T, 3)
    Lb = Eb * block(U) + E * block(U, 3)
    Hd = (A * L) * (r / 2)
    Ld = E * block(M * S * Z)
    return H, L, Hb, Lb, Hd, Ld


def mean_system(p, word, d):
    """Scaled half-sum and half-difference of shooting residuals."""
    m = 6 * len(word)
    n = 2 * m + 1
    F, J, G = mat(n, 1), mat(n, n), mat(n, 1)
    for i in range(m // 3):
        k = 3 * i
        nx = (k + 3) % m
        eps = -1 if not nx else 1
        A, c, U, t = parts(p, word, i)
        _, _, V, _ = parts(p, word, nx // 3)
        w = vector([0, p[m + k], p[m + k + 1]])
        y = vector([0, p[m + nx], p[m + nx + 1]])
        H, L, Hb, Lb, Hd, Ld = pair_exp(A, t, p[m + k + 2], d)
        a = H * (U - c) + (L * w) * d
        v = L * (U - c) + H * w
        residuals = (a + c - V, v - y * eps)
        dt = (A * a, A * v)
        dr = (dt[1] * d, dt[0])
        db = (Hb * (U - c) + (Lb * w) * d, Lb * (U - c) + Hb * w)
        dd = (Hd * (U - c) + (Ld * w) * d + L * w, Ld * (U - c) + Hd * w)
        for h in range(2):
            for j in range(3):
                row = h * m + k + j
                F[row, 0] = residuals[h][j, 0]
                G[row, 0] = dd[h][j, 0]
                for col in (1, 2):
                    J[row, k + col - 1] = (H, L)[h][j, col]
                    J[row, m + k + col - 1] = (L[j, col] * d, H[j, col])[h]
                J[row, k + 2] = dt[h][j, 0]
                J[row, m + k + 2] = dr[h][j, 0]
                J[row, n - 1] = db[h][j, 0]
                if j:
                    J[row, h * m + nx + j - 1] = (-1, -eps)[h]
    F[n - 1, 0] = p[n - 2] - 1
    J[n - 1, n - 2] = 1
    return F, J, G


def proposal(p, word, d):
    for _ in range(6):
        F, J, _ = mean_system(p, word, d.mid())
        u = J.mid().solve(F.mid()).entries()
        p = [(x - y).mid() for x, y in zip(p, u)]
        if max(map(abs, u)) < b("1e-27"):
            break
    return p


def check_cell(guess, word, lo, hi):
    d, h = (hi + lo) / 2, (hi - lo) / 2
    p = proposal(guess, word, d)
    n = len(p)
    F, J, G = mean_system(p, word, d)
    C = J.mid().inv().mid()
    V = C * G
    base = max(z.abs_upper() for z in V.entries()) * h / 5000
    r = [(b("1.5") * abs(z) * h + base).upper() for z in V.entries()]
    assert lo < hi and min(r) > 0
    interval = lo.union(hi)
    for iteration in range(10):
        X = coordinate_box(p, r)
        _, H, R = mean_system(X, word, interval)
        A = identity(n) - C * H
        ball = vector([b(0, t) for t in r])
        fall = A * ball
        rho = weighted(fall, r)
        # Integrate the d derivative at the center over the parameter range.
        B = C * F + (C * R) * b(0, h)
        images = [
            (x.abs_upper() + y.abs_upper()).upper()
            for x, y in zip(B.entries(), fall.entries())
        ]
        eta = max((u / t).upper() for u, t in zip(images, r))
        if eta < 1:
            break
        if eta > 10000:
            raise ArithmeticError("reduce the d step")
        r = [max(t, (u * b("1.2")).upper()) for u, t in zip(images, r)]
    else:
        raise ArithmeticError("d enclosure")
    assert rho < 1
    v = -C * R
    err = weighted(A * v, r) / (1 - rho)
    deriv = v[n - 1, 0] + b(0, r[-1] * err)
    assert deriv < 0
    z = join(X, -lo.sqrt().union(hi.sqrt()))
    if lo == 0:
        m = (n - 1) // 2
        # Both endpoints of each flight, including the seam, are in these
        # boxes for each of the two halves. Only the d=0 parent closes once.
        both = [a.union(c) for a, c in zip(z[:m], z[m:-1])] + [z[-1]]
        counts = verify_flights(both, z[-1], word, 1, [0, 0, 0], details=True)
        assert counts["peaks"] == 5
    else:
        counts = verify_flights(z, z[-1], word * 2, 1, [0, 0, 0], details=True)
        assert counts["peaks"] == 10
    f, _, D = projected(z, word * 2, 1, b(-1), rotate=True)
    margin = f[n - 1, 0]
    assert margin > 0 and abs(D) < 1
    return p, C, r, rho, eta, deriv, D, margin, counts


def first_arc(guess, word, m):
    """Cover q from -1 to zero, with the last cell centered at zero."""
    h = b(1) / (2 * m - 1)
    prev = marker = None
    stats = []
    for j in range(m):
        q = (2 * j + 2 - 2 * m) * h
        start = guess if not j else [z.mid() for z in prev]
        p, _X, C, r, rho, eta, D, audit = proof_cell(start, word, 1, q, h)
        assert audit["peaks"] == 10 and audit["returns"] == 2
        stats.append((rho, eta, D.abs_upper()))
        if not j:
            u = refine(p, word, 1, b(-1))
            lower = enclose_at(u, b(-1), C, r, p, rho, word, 1)
        else:
            assert inside(prev, p, r)
        qm = (-b(1) / 2 - 2 * D) / (1 + D)
        if abs(qm - q) < h:
            assert inside(guess, p, r)
            u = refine(guess, word, 1, qm)
            marker = enclose_at(u, qm, C, r, p, rho, word, 1)
        if j == m - 1:
            deriv = slope(p, C, r, rho, word, 1)
            assert deriv > 0 and marker
            mid = enclose_at(p, b(0), C, r, p, rho, word, 1)
            return lower, marker, mid, deriv, stats
        u = refine(p, word, 1, q + h)
        prev = enclose_at(u, q + h, C, r, p, rho, word, 1)


def second_arc(mid, word, m):
    """From the common q=0 root down to d=0."""
    prev, d0 = split(mid)
    assert d0 > 0 and mid[len(prev) // 2 - 1] < mid[-2]
    stats = []
    margins = []
    speeds = []
    for j in reversed(range(m)):
        lo, hi = d0 * j**2 / m**2, d0 * (j + 1) ** 2 / m**2
        start = [v.mid() for v in prev]
        p, C, r, rho, eta, deriv, D, margin, counts = check_cell(start, word, lo, hi)
        assert inside(prev, p, r), "amplitude chart disconnected"
        assert counts["returns"] == (1 if j == 0 else 2)
        stats.append((rho, eta, D.abs_upper()))
        margins.append(margin.lower())
        speeds.append((-deriv).lower())
        y = proposal(p, word, lo)
        assert inside(y, p, r)
        F, _, _ = mean_system(y, word, lo)
        err = weighted(C * F, r) / (1 - rho)
        prev = coordinate_box(y, [h * err for h in r])
        assert inside(prev, p, r)
    parent = prev[: len(prev) // 2] + [prev[-1]]
    assert min(margins) > b("0.5") and min(speeds) > 1
    return parent, d0, stats


def parent_test(z, word):
    """Check transversality of the parent crossing along the parent branch."""
    audit = verify_flights(z, z[-1], word, 1, [0, 0, 0], details=True)
    assert audit["peaks"] == 5 and audit["returns"] == 1
    F, J, D = projected(z, word, 1, b(-1))
    n = len(z) - 1
    assert abs(D) < 1 and all(t.contains(0) for t in F.entries())
    A = mat(n, n, [J[i, j] for i in range(n) for j in range(n)])
    v = A.solve(vector([-J[i, n] for i in range(n)])).entries()
    slope = sum(J[n, i] * x for i, x in enumerate(v)) + J[n, n]
    assert slope > 0
    return slope


def certify_flip(row, q_cells=176, d_cells=76, digits=60):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    word, s = data(row)
    assert word == [1, -1, -1, 1] * 2 and s == 1
    assert not row.get("offsets") and not row.get("params")
    assert q_cells >= 2 and d_cells >= 2 and digits >= 45
    with ctx.workdps(digits):
        guess = [
            b(v).mid()
            for (_, y, z), t in zip(row["states"], row["t"])
            for v in (y, z, t)
        ]
        guess.append(b(row["beta"]).mid())
        lo, marker, mid, deriv, first = first_arc(guess, word, q_cells)
        parent, d0, second = second_arc(mid, word[:4], d_cells)
        trans = parent_test(parent, word[:4])
        assert lo[-1] < marker[-1] < mid[-1] < parent[-1]
        width = parent[-1] - lo[-1]
        rho, eta, D = map(max, zip(*(first + second)))

        def point(z):
            return {"beta": z[-1].str(digits // 2), "period": sum(z[2::3]).str(24)}

        return {
            "peaks": 10,
            "returns": 2,
            "closure": 1,
            "flights": 16,
            "digits": digits,
            "cells": q_cells + d_cells,
            "image_upper": upper(eta),
            "contraction_upper": upper(rho),
            "abs_signed_det_upper": upper(D),
            "marker": point(marker),
            "lower": {**point(lo), "q": -1},
            "upper": {
                **point(parent),
                "q": 1,
                "event": "period_halving_limit",
                "parent_peaks": 5,
                "parent_returns": 1,
                "doubled_period_limit": (2 * sum(parent[2::3])).str(24),
                "parent_minus_unit_margin_beta_derivative": trans.str(24),
            },
            "width": width.str(24),
            "beta_slope_at_zero": deriv.str(24),
            "width_over_linear_estimate": (width / (2 * abs(deriv))).str(24),
            "q_cells": q_cells,
            "squared_amplitude_cells": d_cells,
            "squared_amplitude_at_zero_trace": d0.str(24),
            "minus_unit_margin_on_amplitude_arc_lower": "0.5",
            "minus_beta_derivative_in_squared_amplitude_lower": "1",
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    base = Path(__file__).resolve().parents[2] / "results"
    seed = next(
        x
        for x in map(
            json.loads, (base / "chua-peak-search/peaks.jsonl").read_text().splitlines()
        )
        if x["K"] == 10
    )
    text = json.dumps(certify_flip(expand(seed)), indent=2, allow_nan=False) + "\n"
    if opt.out:
        opt.out.write_text(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
