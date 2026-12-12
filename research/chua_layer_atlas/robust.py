"""Certify a common parameter tolerance for a selected attracting Chua orbit.

The 4D box and the beta-only segment have the same nominal orbit. The
shooting proof uses a componentwise quadratic remainder, plus a second
linear test at the opposite seam sign to preserve return stability.
"""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from flight_bounds import verify_flights
from validate import data, identity, norm, normalized

if not __debug__:
    raise RuntimeError("Enable assertions for the interval proofs")

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results/chua-layer-forecast"
INVERT = {"A02", "A04", "E02", "E06"}


def setup(row):
    """Fixed shooting center and point preconditioners for both seam signs."""
    ctx.dps = 70
    word, s = data(row)
    u = mat(
        [[b(v).mid()] for X, t in zip(row["states"], row["t"]) for v in [*X[1:], t]]
    )
    beta = b(row["beta"])
    n = len(row["t"])
    d = 3 * n
    J = mat(d, d)
    f = mat(d, 1)
    blocks = []
    for i in range(n):
        X = mat([[word[i // 2]], [u[3 * i, 0]], [u[3 * i + 1, 0]], [1]])
        t = u[3 * i + 2, 0]
        side = word[i // 2] if i % 2 == 0 else 0
        A = M(b(9), -b(8) / 7, -b(5) / 7, beta, side)
        W = (A * t).exp()
        Y = W * X
        v = A * Y
        k = 3 * i
        nx = (k + 3) % d
        flip = s if i == n - 1 else 1
        for j in range(3):
            f[k + j, 0] = Y[j, 0] - flip * (
                u[nx + j - 1, 0] if j else word[((i + 1) % n) // 2]
            )
            J[k + j, k], J[k + j, k + 1], J[k + j, k + 2] = W[j, 1], W[j, 2], v[j, 0]
            if j:
                J[k + j, nx + j - 1] = -flip
        blocks.append((W, X, t, side))
    C = J.mid().inv().mid()
    H = J.mid()
    H[d - 2, 0] = s
    H[d - 1, 1] = s
    D = H.inv().mid()
    return word, s, beta, u, f, C, D, blocks


def M(a, m, n, beta, side):
    """Affine field in homogeneous coordinates (x,y,z,1)."""
    return mat(
        [
            [-a * (1 + (n if side else m)), a, 0, a * side * (n - m)],
            [1, -1, 1, 0],
            [0, -beta, 0, 0],
            [0, 0, 0, 0],
        ]
    )


def bound(blocks, beta, r, allp):
    """Enclose partials in beta[, alpha, m0, m1] by block exponentials."""
    delta = b(0, r) if allp else b(0)
    al, inner, outer = 9 + delta, -b(8) / 7 + delta, -b(5) / 7 + delta
    N = 4 if allp else 1
    n = len(blocks)
    Jp = mat(3 * n, N)
    p = []
    for i, (W0, X, t, side) in enumerate(blocks):
        A = M(al, inner, outer, beta + b(0, r), side)
        P = mat(4 * (N + 1), 4 * (N + 1))
        for j in range(4):
            for k in range(4):
                for h in range(N + 1):
                    P[4 * h + j, 4 * h + k] = A[j, k]
        P[2, 5] = -1
        if allp:
            P[0, 8] = -1 - (outer if side else inner)
            P[0, 9] = 1
            P[0, 11] = side * (outer - inner)
            P[0, 12] = -al if not side else 0
            P[0, 15] = -al * side
            P[0, 16] = -al if side else 0
            P[0, 19] = al * side
        R = (P * t).exp()
        for h in range(N):
            Dh = mat(4, 4, [R[j, 4 * (h + 1) + k] for j in range(4) for k in range(4)])
            v = Dh * X
            for j in range(3):
                Jp[3 * i + j, h] = v[j, 0]
        W = mat(
            4,
            4,
            [
                W0[j, k] + sum(b(0, r) * R[j, 4 * (h + 1) + k] for h in range(N))
                for j in range(4)
                for k in range(4)
            ],
        )
        p.append((A, W, X, t, side))
    return Jp, p


def abs_mat(T):
    return mat(T.nrows(), T.ncols(), [x.abs_upper() for x in T.entries()])


def hessian(p, rad):
    """Per flight, pack the yt, zt and tt Hessian columns and bound log volume."""
    d = len(rad)
    Q = mat(d, d)
    vol = b(0)
    for i, (A, W, X, t, side) in enumerate(p):
        k = 3 * i
        dt = b(0, rad[k + 2])
        a = norm(A) * dt.rad()
        # Taylor in the time increment. The final matrix bounds the
        # induced infinity norm tail entry by entry.
        Wt = (
            W
            + (A * W) * dt
            + (A * (A * W)) * (dt * dt / 2)
            + mat(4, 4, [b(0, norm(W) * a**3 * a.exp() / 6)] * 16)
        )
        start = X + mat(4, 1, [0, b(0, rad[k]), b(0, rad[k + 1]), 0])
        G = A * Wt
        acc = A * G * start
        vol += (t + dt) * A.trace()
        for j in range(3):
            Q[k + j, k], Q[k + j, k + 1], Q[k + j, k + 2] = G[j, 1], G[j, 2], acc[j, 0]
    return Q, vol


def quad(w, v):
    """Products for the three nonzero second partials per flight."""
    out = []
    for i in range(0, len(w), 3):
        y, z, t = w[i : i + 3]
        a, c, h = v[i : i + 3]
        out.extend([y * h + t * a, z * h + t * c, t * h])
    return mat(len(out), 1, out)


def ratio(v, w):
    return max((x / y).upper() for x, y in zip(v.entries(), w))


def proof(seed, anchor, rr, allp):
    """Check all settings at once at the given decimal radius."""
    word, s, beta, u, f, C, D, blocks = seed
    r = b(rr)
    assert 0 < r < b("0.1")
    n = len(blocks)
    d = 3 * n
    # First-derivative enclosures over the whole parameter rectangle,
    # evaluated at the single nominal shooting center.
    Jp, p = bound(blocks, beta, r, allp)
    cover = abs_mat(C * f) + abs_mat(C * Jp) * mat([[r]] * Jp.ncols())
    Jw = mat(d, d)
    for i, (A, W, X, t, side) in enumerate(p):
        k = 3 * i
        nx = (k + 3) % d
        flip = s if i == n - 1 else 1
        speed = A * (W * X)
        for j in range(3):
            Jw[k + j, k], Jw[k + j, k + 1], Jw[k + j, k + 2] = (
                W[j, 1],
                W[j, 2],
                speed[j, 0],
            )
            if j:
                Jw[k + j, nx + j - 1] = -flip
    B = abs_mat(identity(d) - C * Jw)
    # Choose positive weights. Each accepted box has both strict inequalities.
    w = [(x * b("1.01")).upper() for x in cover.entries()]
    assert min(w) > 0
    for attempt in range(3):
        upper = [(x * b("1.5")).upper() for x in w]
        assert max(upper) < 1
        Q, vol = hessian(p, upper)
        R = abs_mat(C * Q)
        for it in range(14):
            assert all(x <= z for x, z in zip(w, upper))
            L = B * mat(d, 1, w)
            H = R * quad(w, w)
            img = cover + L + H / 2
            q = ratio(img, w)
            c = ratio(L + H, w)
            if q < 1 and c < 1:
                break
            if c > 3 or q > 10 or q < 1:
                raise ArithmeticError("shooting box too wide")
            w = [max(x, (z * b("1.03")).upper()) for x, z in zip(w, img.entries())]
            if any(x > z for x, z in zip(w, upper)):
                break
        if q < 1 and c < 1:
            break
    assert q < 1 and c < 1 and all(0 < x <= z for x, z in zip(w, upper)), (
        "no contraction"
    )

    # Nonsingularity with the opposite seam rules out multiplier -1.
    Jw[d - 2, 0] = s
    Jw[d - 1, 1] = s
    Bm = abs_mat(identity(d) - D * Jw)
    Rm = abs_mat(D * Q)
    v = w
    for _ in range(14):
        assert min(v) > 0
        img = Bm * mat(d, 1, v) + Rm * quad(w, v)
        m = ratio(img, v)
        if m < 1:
            break
        v = [x.upper() for x in img.entries()]
    assert m < 1 and vol < 0, "return stability unresolved"

    # The marker is an exact solution in this tube. Test actual weight
    # inequalities, not membership in balls enlarged by radius rounding.
    marker, witness = anchor
    assert abs(b(marker["beta"]) - beta) < r, "marker beta outside box"
    for j, (A, c0, yz, start, stop, t, side, flip) in enumerate(witness):
        for i, z in enumerate([*yz, t]):
            k = 3 * j + i
            assert abs(z - u[k, 0]) < w[k], "marker outside shooting box"
    # The helper uses ordinary interval operations on a scalar times
    # (1,1,1). Each use ranges independently, enclosing the full box.
    y = [x + b(0, g) for x, g in zip(u.entries(), w)] + [b(0, r if allp else 0)]
    check = verify_flights(y, beta + b(0, r), word, s, [1, 1, 1], details=True)
    assert (check["peaks"], check["returns"]) == (marker["peaks"], marker["returns"])
    return {
        "radius": rr,
        "image_ratio": q.str(12),
        "contraction": c.str(12),
        "opposite_seam": m.str(12),
        "log_volume": vol.str(12),
        "cells": check["cells"],
        "period_range": (sum(y[2::3]) * (2 if s == -1 else 1)).str(15),
    }


def propose(seed, allp):
    """Estimate a first radius from the linear response and quadratic remainder."""
    _word, _s, beta, _u, _f, C, _D, blocks = seed
    Jp, p = bound(blocks, beta, b("1e-22"), allp)
    w = (abs_mat(C * Jp) * mat([[1]] * Jp.ncols())).entries()
    Q, _ = hessian(p, [b("1e-22")] * len(w))
    H = abs_mat(C * Q) * quad(w, w)
    return 0.2 * float(max(w) / max(H.entries()))


def choose(seed, anchor, allp, proposal=None):
    """Search only for a sufficient radius, never an optimal tolerance."""
    trial = proposal or propose(seed, allp)
    assert trial > 0
    accepted = None
    for _ in range(24):
        try:
            a = proof(seed, anchor, format(trial, ".2e"), allp)
        except (ArithmeticError, AssertionError, ValueError):
            if accepted:
                break
            trial *= 0.5
        else:
            accepted = a
            trial *= 1.5
    if not accepted:
        raise ArithmeticError("no verified tolerance at the proposed scales")
    return accepted


def refined_polygon(row, witness, samples):
    """Match the terminal time grids of long outer visits."""
    from hashlib import sha256

    from isotopy import prepare, prove, unpack_witness

    with ctx.workdps(125):
        data = []
        for side, A, c, v, t in unpack_witness(row, witness):
            if side and t > 3:
                tail = b(6) if t > 6 else b(3)
                prefix = t - tail
                assert prefix > 0
                data.append((side, A, c, v, prefix))
                data.append((side, A, c, (A * prefix).exp() * v, tail))
            else:
                data.append((side, A, c, v, t))
        xyz, cells = prepare(data, row["inv"], samples)
        prove(cells, data, physical_cones=True)
        digest = sha256(json.dumps(xyz, separators=(",", ":")).encode()).hexdigest()
    return xyz, digest


def polygon(row, witness):
    from card import certify_polygon

    try:
        xyz, cert = certify_polygon(row, witness=witness)
        return xyz, cert["sha256"]
    except ValueError:
        pass
    for samples in (256, 512, 1024):
        try:
            return refined_polygon(row, witness, samples)
        except ValueError:
            if samples == 1024:
                raise


def knot_name(label):
    """The unknot is the identity for connected sum."""
    parts = [part for part in label.split(" # ") if part != "unknot"]
    return " # ".join(parts) or "unknot"


def topology(row, sign, witness):
    from card import analyze, integer_diagram

    xyz, digest = polygon(row, witness)
    for view in (3, 1, 2, 0):
        try:
            L = integer_diagram(xyz, view)
            if sign == -1 and L.crossings:
                L = L.mirror()
            label = analyze(L)["knot"]
        except ValueError:
            continue
        if label != "unresolved":
            return knot_name(label), digest
    raise ArithmeticError("knot name unresolved across the four views")


def design(row, sign=1, knot=None, beta_guess=None, certify_knot=False, *, radii=None):
    """Verify a normalized classical seed and return both tolerances.

    A name passed by the caller is a label unless certify_knot=True.
    """
    assert sign in (1, -1)
    if any(key in row for key in ("params", "offsets", "mark")):
        raise ValueError("use a classical marker seed")
    witness = []
    marker = normalized(row, witness=witness)
    anchor = marker, witness
    assert b(marker["period"]).contains(b(row["period"])), "inconsistent seed period"
    assert sign == 1 or row["inv"] == 1, "a symmetric orbit has one member"
    seed = setup(row)
    if radii is None:
        beta_only = choose(seed, anchor, False, beta_guess)
        joint = choose(seed, anchor, True)
        if not b(beta_only["radius"]) > b(joint["radius"]):
            # Coarse trial factors can miss a beta-only improvement.
            revised = choose(seed, anchor, False, 1.1 * float(joint["radius"]))
            if b(revised["radius"]) > b(beta_only["radius"]):
                beta_only = revised
    else:
        joint = proof(seed, anchor, radii["radius"], True)
        beta_only = proof(seed, anchor, radii["beta_radius"], False)
    digest = None
    if certify_knot:
        label, digest = topology(row, sign, witness)
        if knot is not None:
            assert knot == label, (row["id"], knot, label)
        knot = label
    x, y, z = row["states"][0]

    def signed(a):
        if sign == 1:
            return a
        return a[1:] if a.startswith("-") else "-" + a

    return {
        "beta": row["beta"],
        "radius": joint["radius"],
        "beta_radius": beta_only["radius"],
        "x": x * sign,
        "y": signed(y),
        "z": signed(z),
        "sign": sign,
        "peaks": marker["peaks"],
        "returns": marker["returns"],
        "symmetric": row["inv"] == -1,
        "period": row["period"],
        "knot": knot,
        "polygon_sha256": digest,
        "joint": joint,
        "beta_only": beta_only,
    }


def atlas_row(row, *, replay):
    key = row["id"]
    radii = replay[key] if replay is not None else None
    if "chart" in row:
        from lift import solve

        out = design(solve(row["word"], row["chart"]), certify_knot=True, radii=radii)
        assert out["knot"] != "unresolved", key
        if "peaks" in row:
            assert out["peaks"] == int(row["peaks"])
            assert out["returns"] == int(row["upward_returns"])
            assert str(out["symmetric"]) == row["symmetric"]
            assert out["knot"] == row["knot"]
            for field in ("beta", "period"):
                assert abs(b(out[field]) - b(row[field])) < b("1e-30")
    else:
        sign = -1 if key in INVERT else 1
        cards = json.loads((RESULTS / "cards.json").read_text())
        card = next(x for x in cards if x["id"] == key)
        member = next(z for z in card["members"] if z["sign"] == sign)
        out = design(row, sign, knot=member["knot"], certify_knot=True, radii=radii)
        assert out["polygon_sha256"] == card["polygon_sha256"]
        assert (
            out["peaks"] == card["peaks"] and out["returns"] == card["section_returns"]
        )
        assert b(card["period"]).contains(b(out["period"]))
    for label in ["joint", "beta_only"]:
        assert b(out[label]["period_range"]).contains(b(out["period"]))
    assert b(out["beta_radius"]) >= b(out["radius"])
    if replay is not None:
        assert all(
            out[k] == replay[key][k] for k in out if k not in ("joint", "beta_only")
        )
    print(
        key,
        out["radius"],
        out["beta_radius"],
        flush=True,
        file=sys.stderr,
    )
    return key, out


def word_rows(ids):
    archive = {}
    for stem in ("predictions", "pair-55"):
        with (ROOT / "results/chua-word-prediction" / (stem + ".csv")).open() as f:
            for a in csv.DictReader(f):
                archive[a["chart"] + "_" + a["word"]] = a
    assert len(archive) == 389
    for key in ids or archive:
        chart, word = key.split("_")
        yield dict(id=key, **archive.get(key, {"chart": chart, "word": word}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seeds", type=Path, nargs="?", help="classical shooting seeds")
    parser.add_argument(
        "--words", action="store_true", help="lift CHART_WORD addresses"
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+")
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.words == bool(args.seeds):
        parser.error("supply either a seeds file or --words")
    if args.words:
        rows = list(word_rows(args.id))
        ids = set(args.id) if args.id else {r["id"] for r in rows}
    else:
        ids = (
            set(args.id)
            if args.id
            else {
                r["id"]
                for r in json.loads((RESULTS / "cards.json").read_text())
                if not r["id"].startswith("test_")
            }
        )
        rows = [r for r in json.loads(args.seeds.read_text()) if r["id"] in ids]
        if not args.id:
            assert len(ids) == 34
    assert len(rows) == len(ids) and {r["id"] for r in rows} == ids
    replay = json.loads(args.replay.read_text()) if args.replay else None
    with ProcessPoolExecutor(args.jobs) as pool:
        out = dict(pool.map(partial(atlas_row, replay=replay), rows))
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
