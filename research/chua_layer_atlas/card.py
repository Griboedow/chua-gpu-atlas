"""One layer card from a shooting seed. No catalogue or knot names as input."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
from flint import arb as b
from flint import arb_mat as mat
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from enclose import propagate
from knots import analyze
from polygon import integer_diagram

from isotopy import certify_polygon
from validate import normalized, patch
from voltage_proof import landmarks


def spectrum(proof, s):
    t, d = map(b, [proof["trace_signed"], proof["determinant_signed"]])
    if s == -1:
        t, d = t * t - 2 * d, d * d
    disc = t * t - 4 * d
    if disc >= 0:
        rho = (abs(t) + disc.sqrt()) / 2
    elif disc < 0:
        rho = d.sqrt()
    else:
        rho = d.sqrt().union((abs(t) + abs(disc).sqrt()) / 2)
    return {"trace": t.str(18), "determinant": d.str(18), "radius": rho.str(18)}


def diagram(xyz):
    for view in (3, 1, 2, 0):
        try:
            return integer_diagram(xyz, view)
        except ValueError:
            continue
    raise ArithmeticError("no regular projection within view budget")


def curves(flights, inv, samples=0):
    """Enclose true extrema and mean. Optionally sample each affine flight."""
    integral = mat(3, 1)
    elapsed = b(0)
    wave = []
    values = []
    for A, c, q, start, end, t, r, flip in flights:
        v = mat([[start], [q[0]], [q[1]]]) - c
        integral += c * t + A.solve(propagate(A, v, t) - v)
        for u, _ in landmarks(A, c, v, t, ()):
            values.append((c + propagate(A, v, u))[0, 0])
        if samples:
            a = np.array(A.tolist(), float)
            w = np.array(v.entries(), float)
            eq = np.array(c.entries(), float)
            for u in np.linspace(0, float(t.mid()), samples, endpoint=False):
                wave.append([float(elapsed.mid()) + u, *(eq + expm(a * u) @ w)])
        elapsed += t
    if inv == -1:
        values += [-x for x in values]
        wave += [[u + float(elapsed.mid()), -x, -y, -z] for u, x, y, z in wave]
    lo = hi = values[0]
    for v in values[1:]:
        lo, hi = lo.min(v), hi.max(v)
    return lo, hi, [v * (1 + inv) / 2 / elapsed for v in integral.entries()], wave


def describe(row, marked=False, samples=0, pd=False):
    """A fixed-beta orbit or an exact multiplier marker, plus its inverse if distinct."""
    row = row.get("root", row)
    if "params" in row and "offsets" not in row:
        raise ValueError("supply the exact offsets from the rational base")
    offsets = row.get("offsets", [0, 0, 0])
    flights = []
    if marked:
        m = normalized(row, offsets, witness=flights)
        u, v = map(b, m["multipliers"])
        beta, T, K, H = m["beta"], m["period"], m["peaks"], m["returns"]
        spec = {
            "trace": (u + v).str(18),
            "determinant": (u * v).str(18),
            "radius": abs(u).max(abs(v)).str(18),
            "multipliers": m["multipliers"],
        }
    else:
        m = patch(row, offsets, witness=flights)
        beta, T, K, H = (
            m["beta"],
            m["full_period"],
            m["full_period_x_maxima"],
            m["upward_returns"],
        )
        spec = spectrum(m, row["inv"])
    s = row["inv"]
    out = {
        "id": row.get("id"),
        "beta": beta,
        "period": T,
        "offsets": offsets,
        "normalized": marked,
        "peaks": K,
        "symmetric": s == -1,
        "section_returns": H,
        "full_return": spec,
        "both_outer_regions": s == -1 or len(set(row["regions"][::2])) > 1,
        "members": [],
    }
    lo, hi, mean, wave = curves(flights, s, samples)
    xyz, cert = certify_polygon(row, witness=flights)
    out["polygon_sha256"] = cert["sha256"]
    link = diagram(xyz)
    for sign in [1] if s == -1 else [1, -1]:
        curve = link if sign == 1 or not link.crossings else link.mirror()
        try:
            name = analyze(curve)["knot"]
        except (ValueError, RuntimeError):
            name = "unresolved"
        member = {
            "sign": sign,
            "knot": name,
            "x_range": [v.str(18) for v in ((lo, hi) if sign == 1 else (-hi, -lo))],
            "mean": [(v * sign).str(18) for v in mean],
        }
        if pd or name == "unresolved":
            member["PD"] = curve.PD_code()
        if samples:
            member["txyz"] = [[t, sign * x, sign * y, sign * z] for t, x, y, z in wave]
        out["members"].append(member)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=argparse.FileType("r"))
    p.add_argument("--id", nargs="+")
    p.add_argument("--marked", action="store_true")
    p.add_argument("--pd", action="store_true")
    p.add_argument("--samples", type=int, default=0, help="time samples per flight")
    p.add_argument("--jobs", type=int, default=1)
    a = p.parse_args()
    rows = json.load(a.input)
    if a.id:
        rows = [r for r in rows if r.get("root", r)["id"] in a.id]
        if set(a.id) - {r.get("root", r)["id"] for r in rows}:
            p.error("missing id")
    if not rows:
        p.error("empty input")
    with ProcessPoolExecutor(a.jobs) as pool:
        cards = list(
            pool.map(
                partial(describe, marked=a.marked, samples=a.samples, pd=a.pd), rows
            )
        )
    print(json.dumps(cards, indent=2, allow_nan=False))
