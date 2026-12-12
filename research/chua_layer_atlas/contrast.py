"""Rigorous Chua stability windows by continuation in signed normalized trace.

The verifier consumes approximate seed coordinates and checks an entire
connected arc of primitive cycles, including both spectral endpoints.
See results/chua-contrast/README.md for the argument and scope.
"""

import argparse
import json
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from accuracy import upper
from flight_bounds import verify_flights
from narrow import blocksolve, evaluate
from peak_windows import expand
from validate import data, identity, parts


def frechet(A, t):
    """E=exp(tA), Eb=partial_beta E at fixed t, by a block exponential."""
    block = mat(6, 6)
    for i in range(3):
        for j in range(3):
            block[i, j] = block[i + 3, j + 3] = A[i, j]
    block[2, 4] = -1
    H = (block * t).exp()
    return tuple(
        mat(3, 3, [H[i, j + k] for i in range(3) for j in range(3)]) for k in (0, 3)
    )


def projected(p, word, s, q, *, rotate=False):
    """Shooting residuals, signed transverse trace minus q(1+D) and Jacobian.

    Each off-root projection uses the field at the *target* endpoint.
    At closure this removes the tangent direction on the switching section.
    """
    n = 2 * len(word)
    m = 3 * n + 1
    F, J = mat(m, 1), mat(m, m)
    P = []
    grads = []
    det = b(0)
    detg = mat(m, 1)
    db = mat(3, 3)
    db[2, 1] = -1
    beta = p[-1]
    for i in range(n):
        k = 3 * i
        nx = (k + 3) % (3 * n)
        A, c, X, t = parts(p, word, i)
        _, _, V, _ = parts(p, word, (i + 1) % n)
        sign = 1 if nx else s
        V = V * sign
        E, Eb = frechet(A, t)
        # Keep the rational diagonal entry enclosed when centering beta.
        A0 = mat(A)
        A0[2, 1] = -beta.mid()
        E0 = (A0 * t.mid()).exp()
        E = E0 + (A * E) * (t - t.mid()) + Eb * (beta - beta.mid())
        Et = A * E
        r = E * (X - c) + c - V
        dt = Et * (X - c)
        dfb = Eb * (X - c)
        for j in range(3):
            F[k + j, 0] = r[j, 0]
            J[k + j, k], J[k + j, k + 1], J[k + j, k + 2] = E[j, 1], E[j, 2], dt[j, 0]
            J[k + j, m - 1] = dfb[j, 0]
            if j:
                J[k + j, nx + j - 1] = -sign
        det += A.trace() * t
        detg[k + 2, 0] = A.trace()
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
                rel(mat([[A[j, 1] * sign] for j in range(3)])),
                rel(mat([[A[j, 2] * sign] for j in range(3)])),
                project(Eb) + rel(db * (V - c)),
            ]
        )

    if rotate:
        # Keep each section's first coordinate near the most expanded
        # direction of the previous six flights. These basis changes are
        # fixed for the box and cancel in the cyclic trace, including
        # when one factor in the product is differentiated.
        def basis(i):
            Y = identity(2)
            for k in range(i - 6, i):
                Y = P[k % n].mid() * Y
            j = max(
                range(2), key=lambda j: max(Y[0, j].abs_upper(), Y[1, j].abs_upper())
            )
            a, d = Y[0, j].mid(), Y[1, j].mid()
            return mat([[a, -d], [d, a]])

        U = [basis(i) for i in range(n)]
        for i in range(n):
            B = U[(i + 1) % n].inv()
            P[i] = B * P[i] * U[i]
            grads[i] = [B * g * U[i] for g in grads[i]]
    Q = {}

    def prod(i, j):
        k = (i + j) // 2
        q = P[i] if j == i + 1 else prod(k, j) * prod(i, k)
        Q[i, j] = q
        return q

    D = det.exp() * s
    F[m - 1, 0] = s * prod(0, n).trace() - q * (1 + D)

    def deriv(i, j, tail, prefix):
        if j > i + 1:
            k = (i + j) // 2
            deriv(i, k, tail * Q[k, j], prefix)
            deriv(k, j, tail, Q[i, k] * prefix)
            return
        L = prefix * tail
        nx = (3 * i + 3) % (3 * n)
        for k, G in zip([3 * i + 2, nx, nx + 1, m - 1], grads[i]):
            J[m - 1, k] += s * (L * G).trace()

    deriv(0, n, identity(2), identity(2))
    for k in range(m):
        J[m - 1, k] -= q * D * detg[k, 0]
    return F, J, D


def refine(p, word, s, q):
    """Fast proposals only. No claim follows from a small residual."""
    for _ in range(8):
        F, J, _ = evaluate(p, word, s, q.mid())
        dx = blocksolve(J.mid(), F.mid(), 2 * len(word), s)
        p = [(v - d).mid() for v, d in zip(p, dx)]
        if max(x.abs_upper() for x in dx) < b(10) ** (-ctx.dps // 2 + 8):
            break
    return p


def vector(values):
    return mat(len(values), 1, values)


def weighted(U, r):
    return max((u.abs_upper() / h).upper() for u, h in zip(U.entries(), r))


def inside(x, c, r):
    return all(abs(u - v) < h for u, v, h in zip(x, c, r))


def coordinate_box(p, r):
    return [v + b(0, h) for v, h in zip(p, r)]


def enclose_at(guess, q, C, r, center, rho, w, s):
    """A posteriori contraction estimate for one exact or enclosed q."""
    assert inside(guess, center, r)
    F, _, _ = projected(guess, w, s, q)
    err = weighted(C * F, r) / (1 - rho)
    small = coordinate_box(guess, [h * err for h in r])
    assert inside(small, center, r)
    return small


def proof_cell(guess, word, s, q, h):
    """A single weighted maximum-norm contraction on |q'-q|<=h."""
    p = refine(guess, word, s, q)
    n = len(p)
    F, J, D = projected(p, word, s, q)
    C = J.mid().inv().mid()
    v = vector([b(0)] * (n - 1) + [1 + D])
    V = C * v
    base = max(z.abs_upper() for z in V.entries()) * h / 5000
    r = [(b("1.5") * abs(z) * h + base).upper() for z in V.entries()]
    assert min(r) > 0
    Q = q + b(0, h)
    B = C * F + V * b(0, h)
    for iteration in range(10):
        X = coordinate_box(p, r)
        _, H, det = projected(X, word, s, Q, rotate=(n >= 49 and h < b("0.15")))
        A = identity(n) - C * H
        ball = vector([b(0, t) for t in r])
        fall = A * ball
        rho = weighted(fall, r)
        # Separate the two contributions explicitly, including outward rounding.
        images = [
            (x.abs_upper() + y.abs_upper()).upper()
            for x, y in zip(B.entries(), fall.entries())
        ]
        eta = max((u / t).upper() for u, t in zip(images, r))
        if eta < 1:
            break
        if eta > 100000:
            raise ArithmeticError("reduce the q step")
        r = [max(t, (u * b("1.2")).upper()) for u, t in zip(images, r)]
    else:
        raise ArithmeticError("failed weighted enclosure")
    assert rho < 1 and abs(det) < 1
    audit = verify_flights(X, X[-1], word, s, [0, 0, 0], details=True)
    return p, X, C, r, rho, eta, det, audit


def slope(p, C, r, rho, word, s):
    """Bound d(beta)/dq at q=0 solving J v = (0,...,0,1+D)."""
    zero = b(0)
    x = enclose_at(p, zero, C, r, p, rho, word, s)
    _, J, D = projected(x, word, s, zero)
    h = len(x)
    A = identity(h) - C * J
    ball = vector([b(0, t) for t in r])
    a = weighted(A * ball, r)
    assert a < 1
    d = C * vector([zero] * (h - 1) + [1 + D])
    err = weighted(A * d, r) / (1 - a)
    return d[h - 1, 0] + b(0, r[-1] * err)


def shape_bound(X, word, rho, det):
    """Bound relative variation of |beta'(q)|/(1-q) across a single cell."""

    def spread(t):
        assert not t.contains(0)
        return (t.abs_upper() / t.abs_lower()).log()

    cost = len(X) * ((1 + rho) / (1 - rho)).log() + 2 * spread(1 + det)
    for i in range(2 * len(word)):
        # Incoming x velocities are 9(y + side/7) at the switches.
        cost += spread(X[3 * i] + b(word[i // 2]) / 7)
    return upper(cost.expm1().upper())


def certify(row, intervals=1, digits=160, *, seed_radius=None):
    """Certify the arc near a base-slice seed. Odd mesh keeps q=0 centered."""
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if intervals < 1 or intervals % 2 != 1 or digits < 40:
        raise ValueError(
            "use a positive odd number of intervals and at least 40 digits"
        )
    word, s = data(row)
    if row.get("offsets") or row.get("params"):
        raise ValueError("classical slice only")
    with ctx.workdps(digits):
        guess = [
            b(v).mid()
            for (_, y, z), t in zip(row["states"], row["t"])
            for v in (y, z, t)
        ]
        guess.append(b(row["beta"]).mid())
        return _verify(guess, word, s, intervals, digits, seed_radius)


def _verify(guess, word, s, m, digits, seed_radius):
    h = b(1) / m
    prev = None
    peaks = returns = marker = lo = hi = derivative = None
    ratios = []
    contractions = []
    bound = b(0)
    edge = {}
    for i in range(m):
        q = b(2 * i + 1 - m) / m
        p, X, C, r, rho, eta, det, audit = proof_cell(guess, word, s, q, h)
        ratios.append(eta)
        contractions.append(rho)
        bound = max(bound, det.abs_upper())
        if prev is None:
            peaks, returns = audit["peaks"], audit["returns"]
        else:
            assert inside(prev, p, r), "unproved connection"
            assert (peaks, returns) == (audit["peaks"], audit["returns"])
        if 2 * i + 1 == m:
            derivative = slope(p, C, r, rho, word, s)
        # The marker multiplier is -s/2. Its q depends on the signed determinant.
        lam = -b(s) / 2
        qm = (lam + det / lam) / (1 + det)
        if abs(qm - q) < h:
            assert inside(guess, p, r), "input is not in this marker chart"
            if seed_radius is not None:
                box = coordinate_box(guess, [b(seed_radius)] * len(guess))
                assert inside(box, p, r), "seed neighborhood outside marker cell"
            u = refine(guess, word, s, qm)
            marker = enclose_at(u, qm, C, r, p, rho, word, s)
        left = b(2 * i - m) / m
        right = b(2 * i + 2 - m) / m
        if not i:
            u = refine(p, word, s, left)
            edge[-1] = enclose_at(u, left, C, r, p, rho, word, s)
        u = refine(p, word, s, right)
        prev = enclose_at(u, right, C, r, p, rho, word, s)
        if i == m - 1:
            edge[1] = prev
    assert marker and not derivative.contains(0)
    sign = 1 if derivative > 0 else -1
    lo, hi = edge[-sign], edge[sign]
    assert lo[-1] < marker[-1] < hi[-1], "endpoint order"
    width = hi[-1] - lo[-1]
    assert width > 0
    factor = 1 if s == 1 else 2

    def point(z):
        return {
            "beta": z[-1].str(digits // 2),
            "period": (factor * sum(z[2::3])).str(24),
        }

    result = {
        "peaks": peaks,
        "returns": returns,
        "closure": s,
        "flights": 2 * len(word),
        "digits": digits,
        "cells": m,
        "image_upper": upper(max(ratios)),
        "contraction_upper": upper(max(contractions)),
        "abs_signed_det_upper": upper(bound),
        "marker": point(marker),
        "lower": dict(point(lo), q=-sign),
        "upper": dict(point(hi), q=sign),
        "width": width.str(24),
        "beta_slope_at_zero": derivative.str(24),
        "width_over_linear_estimate": (width / (2 * abs(derivative))).str(24),
    }
    if seed_radius is not None:
        result["marker_chart_seed_radius"] = seed_radius
        result["marker_seed_error_upper"] = upper(
            max((u - v).abs_upper() for u, v in zip(marker, guess))
        )
    if m == 1:
        result["relative_shape_error_upper"] = shape_bound(X, word, rho, det)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    base = Path(__file__).resolve().parents[2] / "results"
    wide = expand(json.loads((base / "chua-contrast/p75-seed.json").read_text()))
    narrow = expand(
        next(
            x
            for x in map(
                json.loads,
                (base / "chua-peak-search/peaks.jsonl").read_text().splitlines(),
            )
            if x["K"] == 75
        )
    )
    a = certify(wide, 5, 65, seed_radius="1e-20")
    c = certify(narrow, 1, 160, seed_radius="1e-43")
    assert a["peaks"] == c["peaks"] == 75
    with ctx.workdps(90):
        assert b(c["marker_seed_error_upper"]) < b("1e-43")
        i = 8043929814836023
        assert i < b(c["lower"]["beta"]) * 2**49 < b(c["upper"]["beta"]) * 2**49 < i + 1
        ratio = b(a["width"]) / b(c["width"])
        assert b("6.6897e49") < ratio < b("6.6898e49")
        result = {"P75": a, "K75": c, "width_ratio": ratio.str(12)}
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if opt.out:
        opt.out.write_text(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
