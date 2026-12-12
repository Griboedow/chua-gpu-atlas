"""Glue certified cubic cells for repeated itineraries and test first exits."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from itertools import combinations_with_replacement, groupby, product
from math import prod
from pathlib import Path

import numpy as np
from barriers import ROOT, FlightChart, b, ctx, member
from tube import first_exit
from words import solve

POWERS = [
    indices
    for degree in range(4)
    for indices in combinations_with_replacement(range(4), degree)
]


def basis(s):
    return [prod((s[j] for j in indices), start=b(1)) for indices in POWERS]


def evaluate(row, monos):
    return sum(
        (b(c) * u for c, u in zip(row[:35], monos, strict=True) if not u.is_zero()),
        b(0),
    )


def inside(cell, xi, X):
    monos = basis(xi)
    return all(
        abs(evaluate(row, monos) - x) < b(row[-1])
        for row, x in zip(cell, X, strict=True)
    )


def glue(first, other, axis, side, face):
    a = [b(int(i == axis) * side) for i in range(4)]
    c = [-v for v in a] if not face else [b(0)] * 4
    p = basis(a)
    x = [evaluate(r, p) + b(0, r[-2]) for r in first]
    if inside(other, c, x):
        return True
    q = basis(c)
    y = [evaluate(r, q) + b(0, r[-2]) for r in other]
    return inside(first, a, y)


def controls(s):
    return [
        b("9.0075") + b(".0075") * s[0],
        b("-1.285") + b(".015") * s[1],
        b("2.575") + b(".005") * s[2],
    ]


def flight_chart(s, word, k, coef, seam=-1):
    a, h, g = controls(s)
    chart = FlightChart(
        b(1),
        word=word,
        s=seam,
        k=k,
        direction=(a - 9, h / a + b(1) / 7, g / a - b(2) / 7),
    )
    return chart, coef[0] + sum(c * v for c, v in zip(coef[1:], s))


def actual(s, word, k, coef, guess, seam=-1):
    chart, T = flight_chart(s, word, k, coef, seam)
    return chart, chart.enclose(list(map(b, guess)), T=T)


def physical(cell, s, r, word, seam=-1):
    n = 2 * len(word)

    def work(mid, rad, flights, depth):
        p = basis([x + b(0, y) for x, y in zip(mid, rad)])
        s0 = [a + c * (x + b(0, y)) for a, c, x, y in zip(s, r, mid, rad)]
        a, h, g = controls(s0)

        @lru_cache(None)
        def val(j):
            row = cell[j]
            return evaluate(row, p) + b(0, row[-2])

        def hit(i):
            if i == n:
                return tuple(seam * v for v in hit(0))
            return word[i // 2], val(3 * i), val(3 * i + 1)

        beta = val(-1)
        assert 14 < beta < b("14.7")
        failed = []
        total = 0
        for i in flights:
            try:
                total += first_exit(
                    a,
                    h,
                    g,
                    beta,
                    1 - h / g,
                    val(3 * i + 2),
                    hit(i),
                    hit(i + 1),
                    word[i // 2] if i % 2 == 0 else 0,
                )
            except (AssertionError, ArithmeticError):
                if depth >= 9:
                    raise
                failed.append(i)
        if failed:
            axis = max(range(4), key=lambda j: float(r[j] * rad[j]) * [1, 2, 1, 0.1][j])
            rr = rad.copy()
            rr[axis] /= 2
            for sign in (-1, 1):
                y = mid.copy()
                y[axis] += sign * rr[axis]
                total += work(y, rr, failed, depth + 1)
        return total

    return work([b(0)] * 4, [b(1)] * 4, range(n), 0)


class Sheet:
    def __init__(self, path, name, seam=-1):
        raw = np.fromfile(path, dtype="<f8")
        assert np.all(np.isfinite(raw))
        self.mesh = tuple(int(x) for x in raw[:4])
        self.k = int(raw[4])
        assert tuple(raw[:5]) == (*self.mesh, self.k)
        self.coef = list(map(b, raw[5:10]))
        if all(v.is_zero() for v in self.coef[1:4]):
            raise ValueError(
                "Classical line cells cannot certify a four-parameter sheet"
            )
        self.name = name
        code = name.partition("_")[2] or "C"
        self.n = 12 * len(code)
        assert (
            self.k % 3 == 2 and 0 <= self.k < self.n and not self.coef[-1].contains(0)
        )
        assert seam == (-1) ** len(code) and min(self.mesh) > 0
        self.seam = seam
        self.word = [(-1) ** (j // 2) for j in range(2 * len(code))]
        count = prod(self.mesh)
        faces = prod(self.mesh[:3])
        flat = raw[10:].reshape(count + 2 * faces, -1)
        assert np.all((flat[:, 0] >= 0) & (flat[:, 0] < 1))
        self.ratio = float(flat[:, 0].max())
        cells = flat[:, 1:].reshape(count + 2 * faces, self.n + 1, 37)
        assert np.all((cells[:, :, -2] > 0) & (cells[:, :, -2] < cells[:, :, -1]))
        self.main = cells[:count].reshape(*self.mesh, self.n + 1, 37)
        self.faces = cells[count:].reshape(2, *self.mesh[:3], self.n + 1, 37)
        self.rad = [b(1) / m for m in self.mesh]

    def center(self, index):
        return [(2 * i + 1) * v - 1 for i, v in zip(index, self.rad)]

    def proof(self, *, boundary_anchor=True):
        """Check mesh and flights. A certified classical subarc can also supply both face signs."""
        joins = 0
        refined = 0
        cnt = 0
        for index in product(*(range(v) for v in self.mesh)):
            s = self.center(index)
            cell = self.main[index]
            cnt += physical(cell, s, self.rad, self.word, self.seam)
            for j, i in enumerate(index):
                if i == 0:
                    continue
                neighbor = list(index)
                neighbor[j] -= 1
                other = self.main[tuple(neighbor)]
                if not glue(cell, other, j, -1, False):
                    pos = s.copy()
                    pos[j] -= self.rad[j]
                    u = [b(-int(i == j)) for i in range(4)]
                    p = basis(u)
                    guess = [evaluate(row, p) for row in cell]
                    _, x = actual(pos, self.word, self.k, self.coef, guess, self.seam)
                    assert inside(cell, u, x) and inside(other, [-v for v in u], x)
                    refined += 1
                joins += 1
            for e in (-1, 1):
                if index[-1] != (0 if e < 0 else self.mesh[-1] - 1):
                    continue
                face = self.faces[(int(e > 0), *index[:3])]
                anchor = boundary_anchor and not any(index[:3])
                if anchor or not glue(cell, face, 3, e, True):
                    chart, x = actual(
                        s[:3] + [b(e)],
                        self.word,
                        self.k,
                        self.coef,
                        face[:, 0],
                        self.seam,
                    )
                    assert inside(cell, [b(0)] * 3 + [b(e)], x) and inside(
                        face, [b(0)] * 4, x
                    )
                    if anchor:
                        assert e * chart.endpoint(x, e)[0][self.n, 0] > 0
                    else:
                        refined += 1
                joins += 1
        return {
            "id": self.name,
            "mesh": list(self.mesh),
            "joins": joins,
            "refined": refined,
            "time_checks": cnt,
            "ratio": self.ratio,
        }

    def classify(self, row, X, positive):
        """Use exact decimal beta and the actual duration of every possible cyclic start."""
        n = len(self.word)
        w = row["regions"][::2]
        if len(w) != n:
            assert not positive
            return
        w = w + [-a for a in w]
        p = X[:-1] + [x if i % 3 == 2 else -x for i, x in enumerate(X[:-1])]
        hits = 0
        for i in [0] if row["id"] == self.name else range(2 * n):
            if (w[i:] + w[:i])[:n] != self.word:
                continue
            z = (p[6 * i :] + p[: 6 * i])[: self.n] + [X[-1]]
            s = [b(-1), -b(1) / 21, -b(5) / 7]
            T0 = self.coef[0] + sum(c * v for c, v in zip(self.coef[1:4], s))
            s.append((z[self.k] - T0) / self.coef[-1])
            if abs(s[-1]) > 1:
                continue
            for index in product(*(range(v) for v in self.mesh)):
                xi = [(t + 1) * m - 2 * j - 1 for t, m, j in zip(s, self.mesh, index)]
                if any(abs(t) > 1 for t in xi):
                    continue
                cell = self.main[index]
                if positive:
                    if not inside(cell, xi, z):
                        continue
                    assert xi[0] == -1 and all(abs(t) < 1 for t in xi[1:])
                    hits += 1
                else:
                    monos = basis(xi)
                    assert any(
                        abs(evaluate(r, monos) - x) > b(r[-2])
                        for r, x in zip(cell, z, strict=True)
                    ), (self.name, row["id"], i)
        assert hits == int(positive)


def group(keys, folder, roots):
    ctx.dps = 75
    records = {row["id"]: row for row in json.loads(roots.read_text())}
    links = json.loads((ROOT / "results/chua-separation/words.json").read_text())
    aliases = {
        row["card"]: row["word"]
        for row in json.loads((ROOT / "results/chua-global/aliases.json").read_text())
    }
    word = links[keys[0]]["word"]
    targets = sorted(
        key for key, r in links.items() if r["word"] == word and r["symmetric"]
    )

    def shot(name):
        if name in records:
            return records[name]
        family, code = name.split("_")
        return solve(code, family)

    inputs = {name: shot(name) for name in targets}
    points = {name: member(row) for name, row in inputs.items()}
    reports = []
    for key in keys:
        assert key in targets
        sheet = Sheet(folder / (key + ".bin"), key)
        report = sheet.proof()
        for name in targets:
            sheet.classify(inputs[name], points[name], aliases.get(name, name) == key)
        report["separate"] = [q for q in targets if aliases.get(q, q) != key]
        reports.append(report)
    return reports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+")
    args = parser.parse_args()
    keys = args.id or [p.stem for p in args.folder.glob("*.bin")]
    if not keys:
        parser.error("no cube enclosures")
    links = json.loads((ROOT / "results/chua-separation/words.json").read_text())

    def word_of(name):
        return links[name]["word"]

    groups = [list(names) for _, names in groupby(sorted(keys, key=word_of), word_of)]
    groups.sort(key=len, reverse=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        result = list(
            pool.map(partial(group, folder=args.folder, roots=args.roots), groups)
        )
    print(
        json.dumps(
            sorted((r for rows in result for r in rows), key=lambda r: r["id"]),
            indent=2,
        )
    )
