"""Interval certification on a duration chart of the alternating S08 series."""

import json
import sys
from pathlib import Path

from flint import acb as z
from flint import arb as b
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.append(str(ROOT / "research/chua_layer_atlas"))
from flight_bounds import verify_flights


def modes(beta, outer):
    """Enclose roots and left eigenvectors in the classical lossless circuit."""
    h = b(18 if outer else -9) / 7

    def p(r):
        return (r + h) * (r * r + r + beta) - 9 * r

    def dp(r):
        return (r * r + r + beta) + (r + h) * (2 * r + 1) - 9

    lo, hi = (-4, -3.9) if outer else (2.1, 2.3)
    assert p(b(lo)) < 0 < p(b(hi))
    R = b(lo).union(b(hi))
    for _ in range(8):
        t = R.mid()
        assert dp(R) > 0
        R = R.intersection(t - p(t) / dp(R))
    real = -(1 + h + R) / 2
    im = (-h * beta / R - real**2).sqrt()
    assert im > 0
    values = []
    for r in [z(R), z(real, im)]:
        l = r + h
        rb = -l / dp(r)
        e = 1 if r.real < 0 else -1
        assert e * r.real < 0
        values.append((r, e, l, l / r, rb, -h * rb / (r * r)))
    return values


def system(X, mark=1, V=None):
    """Modal shooting residuals with columns y,z,t per flight, then beta.

    mark changes only the seam variation. When V is given, compute the
    directional derivative of the y,z,t columns in direction V.
    """
    n = len(X) - 1
    assert n % 24 == 0 and mark in (-1, 1, b(-0.5))
    roots = [modes(X[-1], i) for i in (0, 1)]
    f, J, D = [], [], []
    for k in range(0, n, 3):
        j = (k + 3) % n
        t = X[k + 2]
        side = (-1) ** (k // 12)
        c = b(3) * side / 2 if k % 6 == 0 else b(0)
        for ix, (r, e, l, q, dl, dq) in enumerate(roots[int(k % 6 == 0)]):
            a, d = (k, j) if e == 1 else (j, k)
            sa = mark if a == 0 and j == 0 else 1
            sd = mark if d == 0 and j == 0 else 1
            x = (-1) ** (a // 12) + l * X[a] + q * X[a + 1] + c * (q - 1)
            y = (-1) ** (d // 12) + l * X[d] + q * X[d + 1] + c * (q - 1)
            R = e * r
            E = (R * t).exp()
            dx = dl * X[a] + dq * (X[a + 1] + c)
            dy = dl * X[d] + dq * (X[d + 1] + c)
            row = {
                a: sa * E * l,
                a + 1: sa * E * q,
                d: -sd * l,
                d + 1: -sd * q,
                k + 2: E * R * x,
                n: E * (dx + e * dl * t * x) - dy,
            }
            if V is not None:
                db = V[-1]
                dz = l * V[a] + q * V[a + 1] + dx * db
                de = R * V[k + 2] + e * dl * t * db
                derivative = {
                    a: sa * E * (de * l + dl * db),
                    a + 1: sa * E * (de * q + dq * db),
                    d: -sd * dl * db,
                    d + 1: -sd * dq * db,
                    k + 2: E * ((R * de + e * dl * db) * x + R * dz),
                }
            for attr in ["real", "imag"] if ix else ["real"]:
                f.append(getattr(E * x - y, attr))
                J.append({k: getattr(v, attr) for k, v in row.items()})
                if V is not None:
                    D.append({k: getattr(v, attr) for k, v in derivative.items()})
    return f, J, D


def linear(rows, rhs, phase):
    """Solve the cyclic bordered system by merging adjacent flight blocks.

    The three rows per flight from system() couple only its two endpoint
    states, duration and beta. After eliminating interior variables a block
    still couples only its endpoints and beta. The extra row fixes either
    beta or the final duration.
    """
    n = len(rows)
    assert n > 0 and n % 3 == 0 and len(rhs) == n + 1
    A = [dict(r) for r in rows] + [{phase: b(1)}]
    g = rhs.copy()
    U = []

    def pivot(active, cols):
        for col in cols:
            i = max(
                active,
                key=lambda ii: float(A[ii][col].abs_lower()) if col in A[ii] else -1,
            )
            active.remove(i)
            lead = A[i].pop(col)
            assert not lead.contains(0), ("singular", i, col, lead)
            r = {j: v / lead for j, v in A[i].items()}
            h = g[i] / lead
            U.append((col, r, h))
            for l in active:
                if col not in A[l]:
                    continue
                q = A[l].pop(col)
                g[l] -= q * h
                for j, u in r.items():
                    A[l][j] = A[l].get(j, 0) - q * u
        return active

    def merge(a, d):
        if d - a == 3:
            return pivot(list(range(a, d)) + ([n] if phase == a + 2 else []), [a + 2])
        mid = 3 * ((a + d) // 6)
        return pivot(merge(a, mid) + merge(mid, d), [mid, mid + 1])

    assert phase in (n - 1, n)
    pivot(merge(0, n) + ([n] if phase == n else []), [0, 1, n])
    out = [None] * (n + 1)
    for i, r, h in reversed(U):
        out[i] = h - sum(u * out[j] for j, u in r.items())
    return out


def guess(row):
    w = row["regions"][::2]
    assert row["inv"] == 1 and len(w) % 4 == 0
    assert w == [(-1) ** (i // 2) for i in range(len(w))]
    assert row["regions"][1::2] == [0] * len(w)
    assert len(row["t"]) == len(row["states"]) == 2 * len(w)
    assert all(x[0] == w[i // 2] for i, x in enumerate(row["states"]))
    return [
        b(v).mid() for x, t in zip(row["states"], row["t"]) for v in [*x[1:], t]
    ] + [b(row["beta"]).mid()]


def correct(X, phase, target):
    f, J, _ = system(X)
    u = linear(J, f + [X[phase] - target], phase)
    return [(x - y).mid() for x, y in zip(X, u)], max(v.abs_upper() for v in u)


def single(X, phase, target, rad):
    f, _J, _ = system(X)
    Y = [x + b(0, rad) for x in X]
    _, M, _ = system(Y)
    u = linear(M, f + [X[phase] - target], phase)
    assert max(v.abs_upper() for v in u) < rad, (
        "inclusion",
        max(v.abs_upper() for v in u),
        rad,
    )
    return [x - y for x, y in zip(X, u)]


def marker(row):
    """Root at exact decimal beta, with the supplied flight numbering."""
    if not __debug__:
        raise RuntimeError("Assertions required")
    with ctx.workdps(110):
        X = guess(row)
        phase = len(X) - 1
        beta = b(row["beta"])
        for _ in range(6):
            X, e = correct(X, phase, beta)
            if e < b("1e-49"):
                break
        return single(X, phase, beta, b("1e-47"))


def combine(X, mark, deriv, fixed):
    _, J, D = system(X, mark, deriv)
    n = len(X) - 1
    for r, value in zip(J, fixed):
        r[n] = value
    V = linear(J, [b(0)] * n + [b(1)], n - 1)
    g = [-sum(v * V[i] for i, v in row.items()) for row in D] + [b(0)]
    U = linear(J, g, n - 1)
    return V[-1], U[-1]


def physical(row, X):
    """Verify all contacts, primitivity, asymmetry, peak and return counts."""
    w = row["regions"][::2]
    N = len(w) // 4
    beta = X[-1]
    assert 14 < beta < b("14.7")
    logdet = sum(t * b(-25 if i % 2 == 0 else 2) / 7 for i, t in enumerate(X[2:-1:3]))
    assert logdet < 0
    audit = verify_flights(X, beta, w, 1, [0, 0, 0], details=True)
    assert (audit["returns"], audit["peaks"]) == (N, 5 * N)
    # Opposite signs of successive switch levels already force one
    # crossing per fourth flight. The return total saturates that bound.
    return audit


def chart(row, X):
    """Continue the marker over a duration interval, bounding both event derivatives."""
    n = len(X) - 1
    _, J, _ = system(X)
    fixed = [r[n].mid() for r in J]
    V = linear(J, [b(0)] * n + [b(1)], n - 1)
    # Choose the span and a rectangular tube from first-order estimates.
    shifts = []
    for m in (-1, 1):
        a, d = combine(X, m, V, fixed)
        shifts.append(abs(a / d).abs_upper())
    H = (max(shifts) * b("1.05")).upper()
    d = [(abs(v) * b("1.05") + b("1e-6")).upper() for v in V]
    for _ in range(10):
        Y = [x + b(0, H * g) for x, g in zip(X, d)]
        _, M, _ = system(Y)
        W = linear(M, [b(0)] * n + [b(1)], n - 1)
        if all(
            abs(w) < s and y.contains_interior(x + b(0, H * abs(w)))
            for x, y, w, s in zip(X, Y, W, d)
        ):
            break
        d = [max(s, (abs(v) * b("1.1")).upper()) for v, s in zip(W, d)]
    else:
        raise ArithmeticError("duration continuation failed")
    physical(row, Y)
    for m in (-1, 1):
        _, u = combine(Y, m, W, fixed)
        assert m * u < -1, ("event derivative", m, u)
    return fixed, H, Y, W


def propose(seed, m, fixed):
    """Propose a duration at multiplier m. The interval tests come later."""
    n = len(seed) - 1
    phase = n - 1
    X = [x.mid() for x in seed]
    for _ in range(24):
        f, J, _ = system(X)
        dx = linear(J, f + [b(0)], phase)
        if max(x.abs_upper() for x in dx) > b("1e-66"):
            X = [(x - u).mid() for x, u in zip(X, dx)]
            continue
        v = linear(J, [b(0)] * n + [b(1)], phase)
        g, d = combine(X, m, v, fixed)
        if abs(g) < b("1e-63"):
            break
        X = [(x - u * g / d).mid() for x, u in zip(X, v)]
    else:
        raise ArithmeticError("neutral root proposal failed")
    return X


def event(seed, m, fixed, H, Y, W):
    """Use the derivative bound on the chart to isolate a neutral duration."""
    n = len(seed) - 1
    phase = n - 1
    X = propose(seed, m, fixed)
    trial = single(X, phase, X[phase], b("1e-58"))
    assert all(y.contains_interior(x) for y, x in zip(Y, trial))
    _, M, _ = system(trial, m)
    for r, value in zip(M, fixed):
        r[n] = value
    g = linear(M, [b(0)] * n + [b(1)], phase)[-1]
    eps = b("1e-54")
    assert abs(g) < eps
    T = X[phase] + b(0, eps)
    assert abs(T - seed[phase]) < H
    beta = trial[-1] + W[-1] * b(0, eps)
    return T, beta


def bounds(row, X):
    fixed, H, Y, W = chart(row, X)
    lo, l = event(X, -1, fixed, H, Y, W)
    hi, h = event(X, 1, fixed, H, Y, W)
    assert (lo - X[-2]) * (hi - X[-2]) < 0
    assert l < X[-1] < h
    return {
        "beta_lower": l.str(53),
        "beta_upper": h.str(53),
        "width": (h - l).str(23),
        "lower_sign": -1,
        "upper_sign": 1,
    }


def key(N):
    return str(N // 2) if N % 2 else "e" + str(N // 2 - 1)


def code(N):
    return "CRLRRR" + "LR" * (N - 3)


def old_bounds(row, X):
    """Tie pre-existing short charts to the same decimal marker and phase."""
    sys.path.insert(0, str(ROOT / "research/chua_word_prediction"))
    from lift import solve

    # enclose and solve change the Arb precision. Regenerate the full input
    # to the old anchor test, including all intermediate states and times.
    base, word = row["id"].split("_")
    with ctx.workdps(110):
        from enclose import certify

        assert row == solve(word, base)

    data = json.loads((ROOT / "results/chua-design/index.json").read_text())
    old = next(r for r in data if r["id"] == row["id"])
    assert row["beta"] == old["beta"] and row["states"][0] == [
        old[k] for k in ("x", "y", "z")
    ]
    assert old["neutral"] == [-1, 1] and not old["symmetric"]
    # The original fixed-beta Krawczyk uniqueness box is in switching
    # coordinates. Putting X into that same box identifies the orbit.
    witness = []
    with ctx.workdps(120 if old["window_proof"] == "doubled" else 110):
        cert = certify(
            {"code": row["regions"][::2], "symmetric": False},
            {
                "starts_yz": [x[1:] for x in row["states"]],
                "times": row["t"],
                "beta": row["beta"],
            },
            qr="1e-62",
            br="1e-85",
            witness=witness,
        )
        assert (
            old["returns"] == cert["upward_returns"]
            and old["peaks"] == cert["full_period_x_maxima"]
        )
        assert len(witness) * 3 + 1 == len(X)
        for i, (_, _, yz, _, _, t, _, _) in enumerate(witness):
            assert all(a.contains_interior(X[3 * i + k]) for k, a in enumerate(yz))
            assert t.overlaps(X[3 * i + 2])
    return {
        "beta_lower": old["beta_lower"],
        "beta_upper": old["beta_upper"],
        "width": old["window"],
        "lower_sign": -1,
        "upper_sign": 1,
    }


def details(row, N):
    from window_index import attach_window

    assert row["id"] == "S08_" + code(N) and 8 * N == len(row["t"])
    X = marker(row)
    physical(row, X)
    window = bounds(row, X) if N >= 12 else old_bounds(row, X)

    def digits(x):
        d = x.mid().str(53, radius=False)
        assert abs(b(d) - x) < b("1e-47")
        return d

    record = dict(
        id=row["id"],
        N=N,
        peaks=5 * N,
        beta=row["beta"],
        x=1,
        y=digits(X[0]),
        z=digits(X[1]),
        period=digits(sum(X[2:-1:3])),
        **window,
    )
    aux = {
        "id": row["id"],
        "peaks": 5 * N,
        "returns": N,
        "beta": row["beta"],
        "symmetric": False,
        "window": None,
    }
    attach_window(
        aux, dict(aux, **window, neutral=[-1, 1], proof="torus-windows", full_box=False)
    )
    for k in [
        "short_beta",
        "min_places",
        "center_beta",
        "center_radius",
        "binary64_inside",
    ]:
        record[k] = aux[k]
    from basin import state_radius

    record["state_radius"] = state_radius(row, X, record, physical)
    return record


def one(item):
    folder, N = item
    row = json.loads((folder / (key(N) + ".json")).read_text())
    with ctx.workdps(110):
        return details(row, N)


if __name__ == "__main__":
    import argparse
    from concurrent.futures import ProcessPoolExecutor

    if not __debug__:
        raise RuntimeError("Assertions required")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orbits", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--only", type=int, nargs="+")
    args = p.parse_args()
    Ns = args.only or range(4, 62)
    with ProcessPoolExecutor(args.jobs) as pool:
        out = list(pool.map(one, [(args.orbits, N) for N in Ns]))
    print(json.dumps(out, indent=2))
