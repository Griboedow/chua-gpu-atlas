"""Generate Chua multiplier markers from integer itineraries or critical words.

Compile ../chua_peak_search/count.cpp as count.so first. The finite grid
and Newton iteration are discovery heuristics. Neither failure nor returning
one marker decides existence or uniqueness for an itinerary.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "chua_peak_search"))
sys.path.insert(1, str(HERE.parent / "chua_word_prediction"))
from lift import solve
from polish import polish
from quadratic_words import BASES
from return_map import Chart
from search import prepare, shots
from shooting import Solve, extrema, flight_checks


def itinerary(row):
    """+ stays in a well, - switches. Last transition includes the seam."""
    n = int(row["outer_visits"])
    s = row["switches"].split()
    if (
        n < 1
        or len(s) != n
        or set(s) - {"+", "-"}
        or int(row["symmetric"]) not in (0, 1)
    ):
        raise ValueError("invalid switches or symmetry")
    inv = -1 if int(row["symmetric"]) else 1
    sig = np.array([1 if t == "+" else -1 for t in s])
    turns = np.array(list(map(int, row["outer_peaks"].split())))
    ranks = np.array(list(map(int, row["entry_y_ranks"].split())))
    if np.prod(sig) != inv or len(turns) != n or min(turns) < 1:
        raise ValueError("invalid itinerary")
    if len(ranks) and sorted(ranks) != list(range(1, n + 1)):
        raise ValueError("ranks must be a permutation of 1..n")
    return inv, sig, turns, ranks


def gather(data, n):
    init, res = data
    valid = res[:, n - 1, 0] != 0
    init, res = init[valid], res[valid, :n]
    sides = res[:, :, 0].astype(int)
    sw = sides * np.column_stack((sides[:, 1:], sides[:, 0] * sides[:, -1]))
    y = res[:, :, 2] * sides
    ranks = y.argsort(axis=1).argsort(axis=1) + 1
    diff = init[:, 1:] - res[:, -1, 6:8] * sides[:, -1, None]
    score = np.linalg.norm(diff * [1.0, 0.25], axis=1)
    return init, res, sides, sw, ranks, score


def outer_peaks(D, v):
    times = v[D.z + 2]
    A, _, _, eq = D.mats(v[-1], times)
    X = np.c_[D.s, v[D.z], v[D.z + 1]]
    return np.array(
        [
            sum(k == D.reg[i] for _, k in extrema(A[i], X[i] - eq[i], times[i]))
            for i in range(0, D.n, 2)
        ]
    )


def matches(D, v, address):
    inv, sig, turns, ranks = address
    if not 14.1 <= v[-1] <= 14.55:
        return False
    flight_checks(D, v)
    sides = D.s[::2]
    sw = sides * np.r_[sides[1:], inv * sides[0]]
    rn = (v[D.z[::2]] * sides).argsort().argsort() + 1
    peaks = outer_peaks(D, v)
    return any(
        np.array_equal(sw, np.roll(sig, i))
        and np.array_equal(peaks, np.roll(turns, i))
        and (not len(ranks) or np.array_equal(rn, np.roll(ranks, i)))
        for i in range(len(sig))
    )


def markers(data, row, limit):
    """Cyclic comparison, optionally ignoring ranks. Return multiple candidates."""
    address = itinerary(row)
    inv, sig, turns, rank = address
    init, res, sides, sw, ranks, score = data
    shifts = np.array(
        [
            (sw == np.roll(sig, j)).all(axis=1)
            & ((ranks == np.roll(rank, j)).all(axis=1) if len(rank) else True)
            for j in range(len(sig))
        ]
    )
    ids = np.nonzero((sides[:, -1] == inv) & shifts.any(axis=0))[0]
    tested = 0
    seen = []
    for i in ids[score[ids].argsort()]:
        if tested >= limit:
            break
        D, seed = prepare(init, res, i, len(sig))
        try:
            peaks = outer_peaks(D, seed)
            if not any(
                np.array_equal(peaks, np.roll(turns, j))
                for j in np.nonzero(shifts[:, i])[0]
            ):
                continue
            tested += 1
            v, resid, _ = D.refine(seed)
            if resid >= 1e-9 or not matches(D, v, address):
                continue
            # Suppress near-identical results only as a numerical convenience.
            period = sum(v[D.z + 2]) * (2 if inv == -1 else 1)
            if any(abs(v[-1] - b) < 2e-10 and abs(period - p) < 2e-7 for b, p in seen):
                continue
            root = polish(
                {
                    "id": row["id"],
                    "beta": float(v[-1]),
                    "inv": inv,
                    "regions": D.reg.tolist(),
                    "states": np.c_[D.s, v[D.z], v[D.z + 1]].tolist(),
                    "t": v[D.z + 2].tolist(),
                }
            )
            screen(root)
            seen.append((v[-1], period))
            yield root
        except (ValueError, np.linalg.LinAlgError, ArithmeticError):
            continue


def chart(root):
    """Recover the center-section seed from an actual short marker."""
    ts = np.array(root["t"], float)
    sides = np.array(root["regions"][::2])
    if len(sides) != 2 or root["inv"] != -1:
        raise ValueError("this chart requires two visits per symmetric half")
    j = 1 if sides[0] != sides[1] else 3
    beta = float(root["beta"])
    C = np.array([[9 / 7, 9, 0], [1, -1, 1], [0, -beta, 0]])
    start = np.array(root["states"][j], float)
    t = brentq(lambda t: (expm(C * t) @ start)[0], 0.0, ts[j])
    hit = expm(C * t) @ start
    times = [ts[j] - t, *np.roll(ts, -j - 1)[:-1], t]
    return Chart({"q": [*(-start[0] * hit[1:]), *times], "beta": beta})


def screen(root):
    """Check physical flights of a polished candidate in double precision."""
    times = np.array(root["t"], float)
    state = np.array(root["states"], float)
    D = Solve((np.array(root["regions"]), state[:, 0], times, root["inv"]))
    v = np.r_[np.c_[state[:, 1:], times].ravel(), float(root["beta"])]
    flight_checks(D, v)


def reconstruct(rows, nb=151, ny=801, limit=80):
    """First matching short root, then lift words using the recovered charts."""
    bases = [row for row in rows if not row["chart"]]
    if len({r["id"] for r in rows}) != len(rows):
        raise ValueError("duplicate IDs")
    keys = {r["id"] for r in bases}
    if not keys or any(
        r["chart"] and r["chart"] not in keys.intersection(BASES) for r in rows
    ):
        raise ValueError("include the short base of each critical word in the input")
    for row in bases:
        itinerary(row)
    roots, charts = {}, {}
    lengths = sorted({int(row["outer_visits"]) for row in bases})
    data = shots(nb, ny, max(lengths))
    for n in lengths:
        pool = gather(data, n)
        for row in bases:
            if int(row["outer_visits"]) != n:
                continue
            root = next(markers(pool, row, limit), None)
            if root is None:
                raise ArithmeticError(f"unresolved: {row['id']}")
            roots[row["id"]] = root
    for row in rows:
        key = row["chart"]
        if not key:
            continue
        if key not in charts:
            charts[key] = chart(roots[key])
        root = solve(row["word"], key, return_chart=charts[key])
        screen(root)
        root["id"] = row["id"]
        roots[row["id"]] = root
    return [roots[k] for k in sorted(roots)]


def signed(word, half, nb=151, ny=801, limit=80):
    """Signed counts of outer |x| maxima. The sign labels the visited well."""
    if not word or 0 in word:
        raise ValueError("signed counts must be nonzero")
    s = np.sign(word)
    sig = s * np.r_[s[1:], -s[0] if half else s[0]]
    row = {
        "id": "root",
        "symmetric": int(half),
        "outer_visits": len(s),
        "outer_peaks": " ".join(str(abs(k)) for k in word),
        "switches": " ".join("+" if a > 0 else "-" for a in sig),
        "entry_y_ranks": "",
    }
    pool = gather(shots(nb, ny, len(s)), len(s))
    roots = sorted(markers(pool, row, limit), key=lambda r: float(r["beta"]))
    for i, root in enumerate(roots, 1):
        root["id"] += "_" + str(i)
    return roots


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--addresses", type=Path)
    mode.add_argument("--signed", nargs="+", type=int)
    mode.add_argument("--lift", nargs=2, metavar=("CHART", "WORD"))
    p.add_argument(
        "--half", action="store_true", help="--signed lists half a symmetric cycle"
    )
    p.add_argument("--nb", type=int, default=151)
    p.add_argument("--ny", type=int, default=801)
    p.add_argument("--limit", type=int, default=80)
    a = p.parse_args()
    if a.half and not a.signed:
        p.error("--half requires --signed")
    if min(a.nb, a.ny, a.limit) < 1:
        p.error("grid sizes and attempts must be positive")
    if a.signed:
        result = signed(a.signed, a.half, a.nb, a.ny, a.limit)
    else:
        with (a.addresses or HERE / "addresses.csv").open(newline="") as f:
            table = list(csv.DictReader(f))
        if a.lift:
            key, word = a.lift
            table = [r for r in table if r["id"] == key and not r["chart"]]
            if not table:
                p.error("unknown chart")
            table.append({"id": key + "_" + word, "chart": key, "word": word})
        result = reconstruct(table, a.nb, a.ny, a.limit)
        if a.lift:
            result = [r for r in result if r["id"] != key]
    print(json.dumps(result, indent=2))
    if not result:
        raise SystemExit("unresolved")
