"""Certify the classical beta widths of 21 doubled critical words."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from math import factorial
from pathlib import Path

from flint import acb, ctx
from flint import arb as b
from flint import arb_mat as mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_separation"))
sys.path.insert(0, str(ROOT / "research/chua_layer_atlas"))
from contrast import (
    coordinate_box,
    enclose_at,
    inside,
    projected,
    proof_cell,
    refine,
    vector,
    weighted,
)
from flight_bounds import count_flight, modes, verify_flights
from words import cycle, solve

from validate import data, identity


def doubled(word):
    """Double the critical period in the parity-lexicographic model."""
    from quadratic_words import admissible

    if not admissible(word):
        raise ValueError("Expected an admissible critical word")
    middle = "L" if word.count("R") % 2 else "R"
    return word + middle + word[1:]


def records():
    rows = json.loads((ROOT / "results/chua-design/words.json").read_text())
    out = []
    for row in rows:
        _, w = row["id"].split("_")
        n = len(w)
        if n % 2 == 0 and w[1 : n // 2] == w[n // 2 + 1 :]:
            out.append(row)
    assert len(out) == 21
    return sorted(out, key=lambda r: r["id"])


def intermediate_records():
    """Additional CR settings between the three bases and their CRLR children."""
    rows = []
    for base in ("E05", "S08", "S11"):
        row = solve("CR", base)
        x, y, z = row["states"][0]
        rows.append({"id": row["id"], "beta": row["beta"], "x": x, "y": y, "z": z})
    return rows


def split(x):
    x = fold(x)

    m = (len(x) - 1) // 2
    a = (x[m - 1] - x[2 * m - 1]) / 2
    left, right = x[:m], x[m:-1]
    return (
        [(u + v) / 2 for u, v in zip(left, right)]
        + [(u - v) / (2 * a) for u, v in zip(left, right)]
        + [x[-1]],
        a * a,
    )


def fold(x):
    """Normalize the second half by the parent sign, leaving times unchanged."""
    m = (len(x) - 1) // 2
    sign = (-1) ** (m // 12)
    return (
        x[:m]
        + [v * (1 if i % 3 == 2 else sign) for i, v in enumerate(x[m:-1])]
        + [x[-1]]
    )


def join(x, a):
    m = (len(x) - 1) // 2
    return fold(
        [u + s * a * v for s in (1, -1) for u, v in zip(x[:m], x[m:-1])] + [x[-1]]
    )


def modes2(beta, out):
    """Left modal coordinates and derivatives, in the contracting time direction."""
    h = b(18 if out else -9) / 7
    r, _, _ = modes(b(9), h / 9 - 1, beta, out)
    for i in range(6):
        rm = r.mid()
        r = r.intersection(
            rm
            - ((rm + h) * (rm * rm + rm + beta) - 9 * rm)
            / (3 * r * r + 2 * (1 + h) * r + h + beta - 9)
        )
    sig = -(1 + h + r) / 2
    assert (r < 0 < sig) if out else (sig < 0 < r)
    w = (-h * beta / r - sig * sig).sqrt()
    for x in [r, acb(sig, w)]:
        L = x + h
        db = -L / (x * x + x + beta + L * (2 * x + 1) - 9)
        e = 1 if x.real < 0 else -1
        assert e * x.real < 0
        yield x * e, L, L / x, e * db, db, -h * db / (x * x)


def mean_system(p, word, d):
    """Mean and divided difference of matching equations, with d=a squared."""
    m = 6 * len(word)
    n = 2 * m + 1
    F, J, G = mat(n, 1), mat(n, n), mat(n, 1)
    I = (-1) ** (m // 12)
    for out in [True, False]:
        modes = list(modes2(p[-1], out))
        for k in range(0 if out else 3, m, 6):
            j = (k + 3) % m
            c = b(3) * word[k // 6] / 2 if out else b(0)
            t, h = p[k + 2], p[m + k + 2]
            for ir, (R, L, q, dR, db, dq) in enumerate(modes):
                u, v = (k, j) if (ir == 0) == out else (j, k)

                def state(u, j=j, L=L, q=q, c=c, db=db, dq=dq):
                    s = I if u == 0 and j == 0 else 1
                    o = -s if u == 0 and j == 0 else 1
                    z = s * (word[u // 6] + L * p[u] + q * p[u + 1]) + c * (q - 1)
                    w = o * (L * p[m + u] + q * p[m + u + 1])
                    dz = s * (db * p[u] + dq * p[u + 1]) + c * dq
                    dw = o * (db * p[m + u] + dq * p[m + u + 1])
                    return s, o, z, w, dz, dw

                s, o, z, w, dz, dw = state(u)
                l, r, y, a, dy, da = state(v)
                E = (R * t).exp()
                A = R * h
                x = A * A * d
                cap = 2 if m == 12 else 100
                assert abs(x) < b(1) / cap
                # Simultaneous cosh, sinhc and derivative in x. See the tail bound in the proof.
                jmax = 22 if m == 12 else 15
                T = W = Z = 0
                for i in range(jmax, 0, -1):
                    ai = b(1) / factorial(2 * i + 1)
                    T = T * x + ai * (2 * i + 1)
                    W = W * x + ai
                    Z = Z * x + ai * i
                rad = 2 * b(jmax + 1) / (cap**jmax * factorial(2 * jmax + 2))
                err = acb(b(0, rad), b(0, rad)) if ir else b(0, rad)
                P = E * (1 + T * x + err)
                Q = E * A * (1 + W * x + err)
                Qd = E * A**3 * (Z + err)
                Pd = A * Q / 2
                P1 = dR * (t * P + h * d * Q)
                Q1 = dR * (t * Q + h * P)
                B = P * z + d * Q * w
                C = P * w + Q * z
                f = (B - y, C - a)
                g = (Pd * z + (Q + Qd * d) * w, Pd * w + Qd * z)
                jac = {
                    u: (s * P * L, s * Q * L),
                    u + 1: (s * P * q, s * Q * q),
                    v: (-l * L, b(0)),
                    v + 1: (-l * q, b(0)),
                    k + 2: (R * B, R * C),
                    m + u: (o * d * Q * L, o * P * L),
                    m + u + 1: (o * d * Q * q, o * P * q),
                    m + v: (b(0), -r * L),
                    m + v + 1: (b(0), -r * q),
                    m + k + 2: (d * R * C, R * B),
                    n - 1: (
                        P1 * z + P * dz + d * (Q1 * w + Q * dw) - dy,
                        P1 * w + P * dw + Q1 * z + Q * dz - da,
                    ),
                }
                for ix, key in enumerate(["real", "imag"] if ir else ["real"]):
                    for h1 in [0, 1]:
                        pos = k + ir + ix + m * h1
                        F[pos, 0] = getattr(f[h1], key)
                        G[pos, 0] = getattr(g[h1], key)
                        for k1, v1 in jac.items():
                            J[pos, k1] = getattr(v1[h1], key)
    F[n - 1, 0] = p[-2] - 1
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
    """Weighted contraction and strict monotonicity on one squared-amplitude cell."""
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

    return p, C, r, rho, eta, deriv


def derivbox(p, C, r, rho, word, lo, hi):
    X = coordinate_box(p, r)
    _F, J, G = mean_system(X, word, lo.union(hi))
    A = identity(len(p)) - C * J
    Y = -C * G
    v = Y.mid()
    rest = Y + A * v - v
    err = weighted(rest, r) / (1 - rho)
    return coordinate_box(v.entries(), [t * err for t in r])


def flights(z, word):
    turns = returns = 0
    modes0 = [modes(b(9), -b(i) / 7, z[-1], i == 5) for i in [8, 5]]
    pts = [(word[i // 2], z[3 * i], z[3 * i + 1]) for i in range(2 * len(word))]
    pts.append(pts[0])
    for i in range(2 * len(word)):
        side = word[i // 2] if i % 2 == 0 else 0
        t, u, _ = count_flight(
            b(9),
            -b(8) / 7,
            side * b(3) / 2,
            modes0[abs(side)],
            pts[i],
            pts[i + 1],
            z[3 * i + 2],
            side,
            True,
        )
        turns += t
        returns += u
    assert turns % 2 == returns % 2 == 0
    return turns // 2, returns // 2


def checksign(pp, dp, d, sign, word, lo, hi, counts, depth=0):
    """Check flight counts and negative crossing speed at every possible minus-unit zero."""
    a = sign * lo.union(hi)
    n = len(pp) // 2
    p = [x + y * (a * a - d) for x, y in zip(pp, dp)]
    z = join(p, a)
    try:
        F, J, D = projected(z, word, 1, b(-1), rotate=True)
        margin = F[2 * n, 0]
        if margin.contains(0):
            dz = join([2 * a * y for y in dp], a)
            corr = join([b(0)] * n + p[n:-1] + [b(0)], b(1))
            v = vector([x + y for x, y in zip(dz, corr)])
            assert (J * v)[2 * n, 0] * a < 0
        assert 0 < D < 1
        assert flights(z, word) == counts
        return 1
    except (AssertionError, ArithmeticError):
        if depth >= 11:
            raise
        mi = (lo + hi) / 2
        return checksign(pp, dp, d, sign, word, lo, mi, counts, depth + 1) + checksign(
            pp, dp, d, sign, word, mi, hi, counts, depth + 1
        )


def point(y, word, d, p, C, r, rho):
    assert inside(y, p, r)
    F, _, _ = mean_system(y, word, d)
    t = weighted(C * F, r) / (1 - rho)
    x = coordinate_box(y, [u * t for u in r])
    assert inside(x, p, r)
    return x


def certify(record, *, endpoints=False):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    name = record["id"]
    base, w = name.split("_")
    assert w == doubled(w[: len(w) // 2])
    row = solve(w, base)
    assert row["beta"] == record["beta"]
    assert list(row["states"][0]) == [record[k] for k in ("x", "y", "z")]
    with ctx.workdps(120):
        arcs = []
        _, proof = cycle(row, arcs)
        marker = [v for _, _, yz, _, _, t, _, _ in arcs for v in (*yz, t)] + [
            b(row["beta"])
        ]
    ctx.dps = 75
    full, s = data(row)
    assert s == 1
    assert len(full) == 2 * len(w)
    word = full[: len(full) // 2]
    assert full == word + [(-1) ** (len(w) // 2) * x for x in word]
    g = [v.mid() for v in marker]
    for q in ["-.75", "-1"]:
        g = refine(g, full, 1, b(q))
    p, _, C, r, rho, _, D, audit = proof_cell(g, full, 1, b(-1), b("1e-14"))
    counts = (proof["full_period_x_maxima"], proof["upward_returns"])
    assert counts == (audit["peaks"], audit["returns"])
    lower = enclose_at(p, b(-1), C, r, p, rho, full, 1)
    sign = 1 if lower[len(lower) // 2 - 1] > lower[-2] else -1
    assert sign * (lower[len(lower) // 2 - 1] - lower[-2]) > 0
    assert sign * (marker[len(lower) // 2 - 1] - marker[-2]) > 0
    prev, D = split(lower)
    xmark, dm = split(marker)
    assert 0 < dm < D
    mesh = {"CR": 24, "CRLR": 24, "CRLLRL": 3, "CRLRRRLR": 10, "CRLRRLRLRR": 5}.get(
        w, 2
    )
    match = False
    total = 0
    for i in reversed(range(mesh)):
        lo, hi = D * i / mesh, D * (i + 1) / mesh
        p, C, r, rho, _eta, _deriv = check_cell([x.mid() for x in prev], word, lo, hi)
        assert inside(prev, p, r)
        if lo < dm < hi:
            assert inside(xmark, p, r)
            match = True
        d = (lo + hi) / 2
        center = point(p, word, d, p, C, r, rho)
        dp = derivbox(p, C, r, rho, word, lo, hi)
        total += checksign(center, dp, d, sign, full, lo.sqrt(), hi.sqrt(), counts)
        y = proposal(p, word, lo)
        prev = point(y, word, lo, p, C, r, rho)
    assert match and lower[-1] < marker[-1] < prev[-1]
    parent_sign = (-1) ** (len(w) // 2)
    parent = prev[: len(prev) // 2] + [prev[-1]]
    audit = verify_flights(
        parent, parent[-1], word, parent_sign, [0, 0, 0], details=True
    )
    factor = 2 if parent_sign == 1 else 1
    assert counts == (factor * audit["peaks"], factor * audit["returns"])
    assert 14 < lower[-1] < prev[-1] < b("14.7")
    width = prev[-1] - lower[-1]
    assert width.rad() < b("1e-45")
    if endpoints:
        return {
            "id": name,
            "word": full,
            "lower": [x.str(50) for x in lower],
            "parent": [x.str(50) for x in parent],
            "variation": [x.str(50) for x in prev[len(prev) // 2 : -1]],
        }
    return {
        "id": name,
        "alpha": "9",
        "h0": "-9/7",
        "h1": "18/7",
        "beta_lower": lower[-1].str(36),
        "beta_upper": prev[-1].str(36),
        "width": width.str(36),
        "lower_sign": -1,
        "upper_sign": 1,
        "peaks": counts[0],
        "returns": counts[1],
        "parent_closure": parent_sign,
        "amplitude_cells": mesh,
        "stability_cells": total,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+")
    parser.add_argument(
        "--intermediate",
        action="store_true",
        help="verify the three additional CR windows",
    )
    args = parser.parse_args()
    rows = intermediate_records() if args.intermediate else records()
    if args.id:
        rows = [r for r in rows if r["id"] in args.id]
        if len(rows) != len(set(args.id)):
            parser.error("Unknown doubled word")
    with ProcessPoolExecutor(args.jobs) as pool:
        out = list(pool.map(certify, rows))
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
