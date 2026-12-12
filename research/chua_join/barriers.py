"""Prove a compact flight chart cannot be left by any path of strict sinks."""

import argparse
import json
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
for folder in ("chua_layer_atlas", "chua_separation"):
    sys.path.insert(0, str(ROOT / "research" / folder))
from quadratic import I, J, pairs
from tube import bound, linear, verify
from width_arc import FlightChart, identity, maxabs, radii, vector
from words import b, ctx, cycle, expand, mat

PROOF_DPS = 190

# Flight coordinate, intercept, four coefficients. Last axis points towards +1.
CHARTS = {
    "E12": (17, "1.45478 -.000455 .011565 .000325 .002"),
    "E01": (
        23,
        "0.77817542591 -0.00032783061223 0.0056138449155 0.00052450710095 -0.0011794164412",
    ),
    "E08": (
        17,
        "0.76925955291 -0.00032930846981 0.0055290113473 0.00052420469816 0.001865955136",
    ),
    "E11": (
        17,
        "1.8815714354 -0.0010084408091 0.0082525709046 0.00060767991827 0.0022344195811",
    ),
    "E13": (
        23,
        "0.7631013848 -0.00031615101586 0.0055781915491 0.00051939116886 -0.0034892213896",
    ),
    "K11": (
        5,
        "1.8843355779 -0.0010096519373 0.0083439586906 0.00060999432179 0.0017235578629",
    ),
    "S01": (
        11,
        "0.77492857785 -0.0003311874249 0.00559497666 0.00052700811332 -0.0032378492527",
    ),
    "S02": (
        11,
        "0.77190936913 -0.00033417197113 0.005595904027 0.00053265361414 -0.0013408960695",
    ),
    "E10": (
        5,
        "0.76818343233 -0.00032744723082 0.0055208683993 0.00052248882616 -0.0058000652153",
    ),
}


def border(A, edge, n):
    """Verify the last coordinate of the bordered solution is nonzero."""
    if edge < 0:
        for M in A:
            for i in range(n - 3, n):
                for j in (0, 1):
                    M[i, j] = -M[i, j]
    C = A[0].mid().inv().mid()
    H = [C * M for M in A]
    unit = vector([0] * n + [1])
    # Quadratic predictor for the bordered solution, followed by its residual.
    w = [(C * unit).mid()]
    w.extend([-(H[i] * w[0]).mid() for i in range(1, 5)])
    r = [C * unit - H[0] * w[0]]
    r.extend([-H[i] * w[0] - H[0] * w[i] for i in range(1, 5)])
    for k, (i, j) in enumerate(pairs):
        u = -H[k + 5] * w[0] - H[i + 1] * w[j + 1]
        if i != j:
            u -= H[j + 1] * w[i + 1]
        w.append(u.mid())
        r.append(u - H[0] * w[-1])

    def tail(coefs):
        return sum((c * I for c in coefs), coefs[0] * b(0))

    def parts(vals):
        return tail(vals[1:5]), tail(vals[5:15])

    L, Q = parts(H)
    l, q = parts(w)
    r.append(-L * q - Q * (l + q) - H[-1] * (w[0] + l + q))
    E = identity(n + 1) - bound(H)
    d, eta = radii(E, bound(r).entries())
    assert abs((w[0] + l + q)[n, 0]) > d[-1], (
        "border",
        float((w[0] + l + q)[n, 0]),
        float(d[-1]),
    )
    return eta


class Barrier:
    def __init__(self, row):
        self.name = row["id"]
        self.k, d = CHARTS[self.name]
        self.d = list(map(b, d.split()))
        self.word = row["regions"][::2]
        full = self.word + [-v for v in self.word]
        assert row["inv"] == -1 and all(
            full != full[i:] + full[:i] for i in range(1, len(full))
        )
        self.n = 6 * len(self.word)
        self.x = [
            v
            for p, t in zip(row["states"], row["t"], strict=True)
            for v in (p[1], p[2], t)
        ] + [row["beta"]]
        self.center = list(map(b, ("9.0075", "-1.285", "2.575")))
        self.scales = list(map(b, (".0075", ".015", ".005")))

    def pars(self, s):
        return [c + u * r for c, u, r in zip(self.center, s, self.scales)] + [
            self.d[0] + sum(v * w for v, w in zip(self.d[1:], s))
        ]

    def chart(self, p):
        a, h, k, _T = p
        return FlightChart(
            b(1),
            word=self.word,
            k=self.k,
            direction=(a - 9, h / a + b(1) / 7, k / a - b(2) / 7),
        )

    def cell(self, s, h, edge=0):
        n = self.n
        P = self.pars(s)
        ch = self.chart(P)
        q, _, _, C = ch.refine(self.x, P[-1])
        Pj = self.pars(
            [
                J(w, [r if i == j else b(0) for j in range(4)])
                for i, (w, r) in enumerate(zip(s, h))
            ]
        )
        # The first four linear coefficients approximate the parameter columns.
        f, _ = linear(Pj, [J(w) for w in q], self.word, self.k)
        B = mat(n + 1, 4, [f[i, j + 1] for i in range(n + 1) for j in range(4)])
        v = -(C * B).mid()
        tol = [b(0)] * (n + 1)
        for _ in range(3):
            X = [
                J(w, [v[i, j] for j in range(4)], d=I * tol[i]) for i, w in enumerate(q)
            ]
            f, A = linear(Pj, X, self.word, self.k)
            assert maxabs(C * f * vector([1] + [0] * 15)) < b("1e-40")
            assert maxabs(ch.I - C * A[0]) < b("1e-40")
            # Precondition before summing the polynomial terms over the unit cube.
            y = C * f * vector([1] + [I] * 14 + [1])
            E = ch.I - bound([C * M for M in A])
            d, eta = radii(E, y.entries())
            # A successful radius must lie inside the same tube used to bound A.
            if all(g < t for g, t in zip(d, tol)):
                break
            tol = [u * 2 + b("1e-24") for u in d]
        else:
            raise ArithmeticError("tube too small")
        XX = [(w.x + w.d).real for w in X]
        assert 14 < XX[-1] < b("14.7")
        cnt = verify([u.x.real for u in Pj], XX, self.word)
        if edge:
            # No zero of M_edge on the face. One signed point fixes its sign.
            rho = border(A, edge, n)
            eta = max(eta, rho)
            u = ch.enclose(q, T=P[-1])
            assert edge * ch.endpoint(u, edge)[0][n, 0] > 0
            assert all(abs(w - z) < r for w, z, r in zip(u, q, tol))
        return q, v, tol, eta, cnt, XX


def data(path):
    rows = {r["id"]: r for r in json.loads(path.read_text())}
    for line in (
        (ROOT / "results/chua-peak-search/peaks.jsonl").read_text().splitlines()
    ):
        r = json.loads(line)
        if r["K"] in (7, 11, 13, 15):
            row = expand(r)
            rows[row["id"]] = row
    return rows


SMALL = (1, 3, 1, 6)
MEDIUM = (2, 6, 2, 8)
MESH = {
    key: (SMALL if key in ["K11", "S01", "E10", "E11"] else MEDIUM) for key in CHARTS
}


@lru_cache(None)
def design():
    records = json.loads((ROOT / "results/chua-design/index.json").read_text())
    peaks = {
        "K" + str(r["K"]): r
        for r in map(
            json.loads,
            (ROOT / "results/chua-peak-search/peaks.jsonl").read_text().splitlines(),
        )
    }
    return {r["id"]: r for r in records}, peaks


def member(row):
    """Match the exact decimals, up to inversion of a symmetric orbit."""
    name = row["id"]
    records, peaks = design()
    entry = records[name]
    assert entry["symmetric"] and row["inv"] == -1 and entry["beta"] == row["beta"]
    start = row["states"][0]
    if name.startswith("K"):
        start = [start[0], *peaks[name]["yz"]]
    sign = Fraction(entry["x"]) / Fraction(start[0])
    assert abs(sign) == 1
    assert all(
        Fraction(entry[k]) == sign * Fraction(str(x))
        for k, x in zip("xyz", start, strict=True)
    )
    with ctx.workdps(190 if name.startswith("K") else 110):
        arcs = []
        _, proof = cycle(row, arcs)
        assert proof["full_period_x_maxima"] == entry["peaks"]
        assert proof["upward_returns"] == entry["returns"]
        return [v for _, _, yz, _, _, t, _, _ in arcs for v in (*yz, t)] + [
            b(row["beta"])
        ]


def predictor(cell, u):
    q, v, _tol, *_ = cell
    return (vector(q) + v * vector(u)).entries()


def contains(cell, u, x):
    return all(
        abs(t - y) < r for t, y, r in zip(x, predictor(cell, u), cell[2], strict=True)
    )


def glue(br, point, left, right, d):
    """Check a common solution at one point of a connected shared face."""
    u = [b(int(i == d)) for i in range(4)]
    v = [-y for y in u]
    guess = predictor(left, u)
    params = br.pars(point)
    z = br.chart(params).enclose(guess, T=params[-1])
    assert contains(left, u, z) and contains(right, v, z)


def shifts(br, row):
    w = row["regions"][::2]
    if len(w) != len(br.word):
        return []
    w = w + [-v for v in w]
    return [j for j in range(len(w)) if (w[j:] + w[:j])[: len(br.word)] == br.word]


def run(name, path):
    """Check the full cubical mesh, its unstable faces and all neighboring joins."""
    rows = data(path)
    ctx.dps = PROOF_DPS
    row = rows[name]
    br = Barrier(row)
    assert br.k % 3 == 2 and not br.d[-1].contains(0)
    links = json.loads((ROOT / "results/chua-separation/words.json").read_text())
    separate = sorted(
        i
        for i, r in links.items()
        if i != name and r["word"] == links[name]["word"] and r["symmetric"]
    )
    targets = []
    for key in separate:
        p = member(rows[key])
        # Enumerate every outward rotation, including starts on the inverted half.
        for shift in shifts(br, rows[key]):
            times = p[2:-1:3]
            targets.append(
                times[2 * shift % len(times) :] + times[: 2 * shift % len(times)]
            )
    # Recover the exact normalized coordinate of the fixed-decimal design point.
    seed = member(row)
    s0 = [
        (a - y) / h
        for a, y, h in zip([b(9), -b(9) / 7, b(18) / 7], br.center, br.scales)
    ]
    s0.append((seed[br.k] - br.pars(s0 + [b(0)])[-1]) / br.d[-1])
    assert abs(s0[-1]) < 1
    mesh = MESH[name]
    h = [b(1) / n for n in mesh]
    cells = {}
    ratios = []
    nc = 0
    matches = 0
    joins = 0
    for index in product(*(range(n) for n in mesh)):
        s = [-1 + (2 * j + 1) * u for j, u in zip(index, h)]
        try:
            cell = br.cell(s, h)
            cells[index] = cell
            _, _, _, eta, cnt, XX = cell
            ratios.append(eta)
            nc += cnt
            assert all(
                any(not x.overlaps(y) for x, y in zip(XX[2:-1:3], ts, strict=True))
                for ts in targets
            )
            u = [(p - v) / w for p, v, w in zip(s0, s, h)]
            # Classical alpha=9 lies exactly on the lower face in axis 0.
            if all(abs(t) < 1 for t in u[1:]) and index[0] == 0:
                assert contains(cell, u, seed)
                matches += 1
            for d, i in enumerate(index):
                if i == 0:
                    continue
                neighbor = list(index)
                neighbor[d] -= 1
                pt = s.copy()
                pt[d] -= h[d]
                glue(br, pt, cells[tuple(neighbor)], cell, d)
                joins += 1
            for e in (-1, 1):
                if index[-1] != (0 if e < 0 else mesh[-1] - 1):
                    continue
                pt = s[:-1] + [b(e)]
                face = br.cell(pt, h[:-1] + [b(0)], e)
                u = [b(0)] * 3 + [b(e)]
                params = br.pars(pt)
                z = br.chart(params).enclose(face[0], T=params[-1])
                assert contains(cell, u, z) and contains(face, [b(0)] * 4, z)
                ratios.append(face[3])
                nc += face[4]
                joins += 1
        except Exception as exc:
            raise ArithmeticError((name, index)) from exc
    assert matches == 1
    return {
        "id": name,
        "separate": separate,
        "mesh": list(mesh),
        "cells": len(cells),
        "face_cells": len(ratios) - len(cells),
        "joins": joins,
        "ratio": max(ratios).upper().str(7),
        "flight": (br.k + 1) // 3,
        "chart": CHARTS[name][1].split(),
        "time_checks": nc,
    }


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    from functools import partial

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+", choices=MESH, default=list(MESH))
    args = parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        print(
            json.dumps(list(pool.map(partial(run, path=args.roots), args.id)), indent=2)
        )
