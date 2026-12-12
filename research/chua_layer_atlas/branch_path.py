"""Prove continuation of the selected word14_23 marker to its first turn.

Use beta as the parameter. Propagate each scalar mode in its contracting
direction, adjoining a transverse eigenvector for the prescribed multiplier.
See BRANCH.md for the proof, in particular the endpoint and overlap tests.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import pairwise
from pathlib import Path

import numpy as np
from accuracy import upper
from approach import SHIFT, adaptive
from flight_bounds import verify_flights
from flint import acb as z
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx
from fold_inverse import anchor, inverse
from validate import data, identity, norm, normalized

# Phase and eigenvector normalization for the selected orbit.
PIVOT = 11
FRACTIONS = ("0", "0.12", "0.25", "0.34", "0.4", "0.435", "0.437", "0.43725", "fold")


def modes(a, beta, d, outer):
    """Enclose roots, left eigenvectors and derivatives in a and beta."""
    da, dm0, dm1 = d
    alpha = 9 + da * a
    m0, m1 = -b(8) / 7 + dm0 * a, -b(5) / 7 + dm1 * a
    c = (m1 - m0) / (1 + m1) if outer else b(0)
    dc = (dm1 - dm0 - c * dm1) / (1 + m1) if outer else b(0)
    m, dm = (m1, dm1) if outer else (m0, dm0)
    h = alpha * (1 + m)
    dh = da * (1 + m) + alpha * dm

    def p(r):
        return (r + h) * (r * r + r + beta) - alpha * r

    def dp(r):
        return (r * r + r + beta) + (r + h) * (2 * r + 1) - alpha

    lo, hi = (-4, -3.9) if outer else (2.1, 2.3)
    assert p(b(lo)) < 0 < p(b(hi))
    R = b(lo).union(b(hi))
    for _ in range(5):
        t = R.mid()
        assert dp(R) > 0
        R = R.intersection(t - p(t) / dp(R))
    real = -(1 + h + R) / 2
    im = (-h * beta / R - real**2).sqrt()
    assert im > 0
    values = []
    for r in [z(R), z(real, im)]:
        left = r + h
        ra = (da * r - dh * (r * r + r + beta)) / dp(r)
        rb = -left / dp(r)
        eps = 1 if r.real < 0 else -1
        assert eps * r.real < 0
        values.append(
            (
                r,
                eps,
                left,
                left / r,
                [
                    (dr, dr + u, (u * r - h * dr) / (r * r), v)
                    for dr, u, v in [(ra, dh, dc), (rb, b(0), b(0))]
                ],
            )
        )
    return c, values


def system(x, beta, word, d):
    """Return residual, state Jacobian and beta column for direct closure.

    The unknowns are (y,z,time) per flight, a, then a variation for
    every flight triple. The complex projection gives two real equations.
    """
    # Direct closure. Last state is scaled by lambda only in the variational problem.
    m = 6 * len(word)
    n = 2 * m + 1
    F, J, g = mat(n, 1), mat(n, n), mat(n, 1)
    pairs = [modes(x[m], beta, d, outer) for outer in (False, True)]
    for i in range(2 * len(word)):
        k = 3 * i
        j = (k + 3) % m
        c, roots = pairs[(i + 1) % 2]
        c = c * word[i // 2]
        for ix, (r, e, left, q, part) in enumerate(roots):
            h, rhs = (k, j) if e == 1 else (j, k)
            mh = b("-0.5") if h == 0 and j == 0 else b(1)
            mr = b("-0.5") if rhs == 0 and j == 0 else b(1)
            # Relative endpoint positions projected onto (1, r+h, (r+h)/r).
            u, v = (
                word[h // 6] - c + left * x[h] + q * (x[h + 1] + c),
                word[rhs // 6] - c + left * x[rhs] + q * (x[rhs + 1] + c),
            )
            t = x[k + 2]
            dt = x[m + k + 3]
            R = e * r
            E = (R * t).exp()
            vi = mh * (left * x[m + h + 1] + q * x[m + h + 2])
            vj = mr * (left * x[m + rhs + 1] + q * x[m + rhs + 2])
            Y = vi + R * dt * u
            f = E * u - v
            w = E * Y - vj
            jj = {h: E * left, h + 1: E * q, rhs: -left, rhs + 1: -q, k + 2: E * R * u}
            ww = {
                h: E * R * dt * left,
                h + 1: E * R * dt * q,
                k + 2: E * R * Y,
                m + h + 1: E * mh * left,
                m + h + 2: E * mh * q,
                m + rhs + 1: -mr * left,
                m + rhs + 2: -mr * q,
                m + k + 3: E * R * u,
            }
            # The two parameter columns use the same local derivative.
            for p, (dr, dl, dq, dc) in enumerate(part):
                dc = dc * word[i // 2]
                du = dl * x[h] + dq * (x[h + 1] + c) + (q - 1) * dc
                dv = dl * x[rhs] + dq * (x[rhs + 1] + c) + (q - 1) * dc
                dvi = mh * (dl * x[m + h + 1] + dq * x[m + h + 2])
                dvj = mr * (dl * x[m + rhs + 1] + dq * x[m + rhs + 2])
                jj[m + p * n] = E * (du + e * dr * t * u) - dv
                ww[m + p * n] = (
                    E * (dvi + e * dr * dt * u + R * dt * du + e * dr * t * Y) - dvj
                )
            for offset, fn in enumerate(["real", "imag"] if ix else ["real"]):
                a = k + ix + offset
                F[a, 0] = getattr(f, fn)
                F[a + m, 0] = getattr(w, fn)
                for entries, row in ((jj, a), (ww, a + m)):
                    for col, val in entries.items():
                        y = getattr(val, fn)
                        if col >= n:
                            g[row, 0] = y
                        else:
                            J[row, col] = y
    F[n - 1, 0] = x[m + 1 + PIVOT] - 1
    J[n - 1, m + 1 + PIVOT] = 1
    return F, J, g


def vect(a):
    return mat(len(a), 1, list(a))


def refine(y, beta, args):
    """Find a numerical center, a preconditioner and an approximate tangent."""
    for _ in range(7):
        F, J, g = system(y, beta, *args)
        if max(f.abs_upper() for f in F.entries()) < b("1e-36"):
            C = J.mid().inv().mid()
            return y, F, C, (-C * g).mid()
        y = (vect(y) - J.mid().solve(F.mid())).mid().entries()
    raise ValueError("numerical refinement")


def mulnorm(z, r):
    return max((u.abs_upper() / s).upper() for u, s in zip(z.entries(), r))


def tube(y, F, C, V, beta, h, args, final=False):
    """Validate a graph in an affine tube of half-length h."""
    assert h > 0 and h.is_exact()
    m = len(y) // 2
    H = b(0, h)
    # Trial widths reflect the increasing sensitivity near the fold.
    K = 300000 if beta > b("14.5535") else 110000 if beta > b("14.5505") else 55000
    r = [(h * h * (K if i == m else K / 12)).mid() for i in range(len(y))]
    Z = vect([b(0, w) for w in r])
    Y = (vect(y) + V * H + Z).entries()
    B = beta + H
    _, M, g = system(Y, B, *args)
    E = identity(len(y)) - C * M
    A = C * (g + M * V)
    q = mulnorm(E * Z, r)
    test = mulnorm(C * F + H * A + E * Z, r)
    # For the tangent error e, e = -A + E e. Certify the
    # derivative enclosure independently of the position residual.
    deriv = -A + E * (Z / h)
    derivative_test = mulnorm(deriv * h, r)
    assert derivative_test < 1
    slope = V[m, 0] + deriv[m, 0]
    assert test < 1 and q < 1, ("test", float(test), float(q))
    assert mulnorm(C * F, r) + q * b("1e-7") < b("1e-7")
    assert final or slope > 0, ("slope", slope)
    word, dirn = args
    flights = verify_flights(Y[: m + 1], B, word, 1, dirn, details=True)
    assert flights["peaks"] == 14 and flights["returns"] == 4
    a = Y[m]
    alpha = 9 + dirn[0] * a
    ms = -b(8) / 7 + dirn[1] * a, -b(5) / 7 + dirn[2] * a
    D = sum(
        (-1 - alpha * (1 + ms[1 - i % 2])) * Y[3 * i + 2] for i in range(m // 3)
    ).exp()
    assert 0 < D < b("0.5")
    return max(test, derivative_test, q), slope, r


def extend(base, beta, args):
    """Enclose the unique normalized eigenvector at an exact marker.

    The multiplier identity already implies singularity. Select a row
    to replace numerically, then verify the resulting square solve.
    """
    m = len(base) - 1
    _, J, _ = system(base + [b(0)] * m, beta, *args)
    A = mat(m, m, [J[m + i, m + 1 + j] for i in range(m) for j in range(m)])
    i = int(
        np.argmax(
            abs(
                np.linalg.svd(np.array([float(w) for w in A.entries()]).reshape(m, m))[
                    0
                ][:, -1]
            )
        )
    )
    for j in range(m):
        A[i, j] = int(j == PIVOT)
    u = mat(m, 1)
    u[i, 0] = 1
    assert norm(identity(m) - A.mid().inv().mid() * A) < 1
    v = A.solve(u)
    assert all(w.is_finite() for w in v.entries())
    return base + v.entries()


def endpoint(row, a):
    word, s = data(row)
    assert s == 1
    with ctx.workdps(130):
        d = [b(u) for u in SHIFT]
        if a == "fold":
            inverse(row)
            y, _, B = anchor(row, (word, s, b(-1) / 2, d))
        else:
            p = adaptive(row, SHIFT, a) if a != "0" else row
            witness = []
            result = normalized(p, p.get("offsets", [0] * 3), witness=witness)
            assert result["peaks"] == 14 and result["returns"] == 4
            B = -witness[0][0][2, 1]
            y = [v for arc in witness for v in [arc[2][0], arc[2][1], arc[5]]] + [b(a)]
        values = extend(y, B, (word, d)) + [B]
        # Share the same outward boxes at each junction, also across processes.
        result = [v.str(56) for v in values]
        assert all(b(t).contains(x) for t, x in zip(result, values))
        return result


def route(item):
    word, a0, a1, first, last = item
    ctx.prec = 165
    args = word, [b(v) for v in SHIFT]
    *start, b0 = map(b, first)
    *end, b1 = map(b, last)
    m = len(start) // 2
    assert b0 < b1 and start[m] < end[m]
    y = [w.mid() for w in start]
    beta = (b0 - b("1e-32")).mid()
    h = b("5e-5").mid()
    prev = None
    worst = b(0)
    samples = []
    for count in range(1, 901):
        y, F, C, V = refine(y, beta, args)
        gap = b1 - beta
        assert gap > 0
        # The last short chart is covered by the inverse fold proof.
        final = a1 == "fold" and gap < b("8e-13")
        if a1 == "fold":
            h = b("9e-13").mid() if final else min(h, (gap * b("0.15")).mid())
        while True:
            try:
                test, _, r = tube(y, F, C, V, beta, h, args, final)
                break
            except (ArithmeticError, AssertionError):
                if final or h < b("1e-16"):
                    raise
                h = (h * b("0.72")).mid()
        worst = max(worst, test)
        if prev is None:
            # At the actual starting beta the independently enclosed
            # marked solution lies strictly inside this tube.
            assert (
                abs(b0 - beta) < h
                and mulnorm(vect(start) - vect(y) - V * (b0 - beta), r) < 1
            )
        else:
            u, p, w, r0, h0 = prev
            assert 0 < beta - p < h0
            tiny = vect([b(0, rad * b("1e-7")) for rad in r])
            assert mulnorm(vect(y) + tiny - vect(u) - w * (beta - p), r0) < 1
        samples.append([beta.str(26, radius=False), y[m].str(26, radius=False)])
        if gap < h:
            assert final or a1 != "fold"
            assert mulnorm(vect(end) - vect(y) - V * gap, r) < 1
            if final:
                assert gap < b("1e-12")
            return {
                "start": a0,
                "stop": a1,
                "charts": count,
                "ratio_upper": upper(worst),
            }, samples
        prev = y, beta, V, r, h
        beta = (beta + h * b("0.96")).mid()
        y = (vect(y) + V * (beta - prev[1])).mid().entries()
        h = min(h * b(1.09), b("8e-5")).mid()
    raise ArithmeticError("chart budget exceeded")


def certify(row, jobs):
    if not __debug__:
        raise RuntimeError("Enable assertions for the certificate")
    word, s = data(row)
    if row["id"] != "word14_23" or s != 1 or len(word) != 10 or "offsets" in row:
        raise ValueError("expected the original direct word14_23 marker")
    anchors = {a: endpoint(row, a) for a in FRACTIONS}
    tasks = [(word, u, v, anchors[u], anchors[v]) for u, v in pairwise(FRACTIONS)]
    with ProcessPoolExecutor(jobs) as pool:
        blocks = list(pool.map(route, tasks))
    charts = [part for part, _ in blocks]
    samples = [point for _, curve in blocks for point in curve]
    assert len(samples) == sum(item["charts"] for item in charts)
    # Plot the midpoints of the certified endpoint enclosures.
    with ctx.workdps(70):
        samples[0] = [b(anchors["0"][-1]).mid().str(26, radius=False), "0"]
        samples.append(
            [
                b(anchors["fold"][j]).mid().str(26, radius=False)
                for j in (-1, 6 * len(word))
            ]
        )
    return {
        "id": row["id"],
        "direction": SHIFT,
        "multiplier": "-0.5",
        "start_beta": anchors["0"][-1],
        "fold_beta": anchors["fold"][-1],
        "fold_fraction": anchors["fold"][6 * len(word)],
        "peaks": 14,
        "upward_returns": 4,
        "chart_count": sum(item["charts"] for item in charts),
        "segments": charts,
        "sample_columns": ["beta", "fraction"],
        "samples": samples,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    (row,) = [r for r in json.loads(args.input.read_text()) if r["id"] == "word14_23"]
    print(json.dumps(certify(row, args.jobs), indent=2, allow_nan=False))
