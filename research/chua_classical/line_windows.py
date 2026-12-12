"""Verify classical windows for repeated Chua itineraries, including direct returns."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache, partial
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_layer_atlas"))
sys.path.insert(0, str(ROOT / "research/chua_join"))
from flight_bounds import count_flight, modes
from repetitions import FlightChart, b, basis, ctx, evaluate, glue, inside
from words import cycle, solve


def anchor(row, record):
    assert record["id"] == row["id"] and record["beta"] == row["beta"]
    assert record["symmetric"] == (row["inv"] == -1)
    sign = Fraction(record["x"]) / Fraction(row["states"][0][0])
    assert abs(sign) == 1
    assert all(
        Fraction(record[k]) == sign * Fraction(str(x))
        for k, x in zip("xyz", row["states"][0])
    )
    witness = []
    with ctx.workdps(110):
        _, proof = cycle(row, witness)
        assert proof["full_period_x_maxima"] == record["peaks"]
        assert proof["upward_returns"] == record["returns"]
        return [v for _, _, yz, _, _, t, _, _ in witness for v in (*yz, t)] + [
            b(row["beta"])
        ]


class Line:
    def __init__(self, path):
        name = path.stem
        base, _, code = name.partition("_")
        assert base in ("S08", "S11", "E05")
        repeats = len(code) or 1
        self.word = [(-1) ** (j // 2) for j in range(2 * repeats)]
        self.seam = (-1) ** repeats
        self.n = 12 * repeats
        raw = np.fromfile(path, dtype="<f8")
        assert np.all(np.isfinite(raw))
        self.fixed = [b(0)] * 3
        self.steps = int(raw[3])
        self.k = int(raw[4])
        assert tuple(raw[:5]) == (1, 1, 1, self.steps, self.k)
        assert self.steps >= 1 and 0 <= self.k < self.n and self.k % 3 == 2
        assert np.all(raw[6:9] == 0) and raw[9] != 0
        self.t0 = b(raw[5])
        self.H = b(raw[9])
        z = raw[10:].reshape(self.steps + 2, -1)
        assert np.all((z[:, 0] >= 0) & (z[:, 0] < 1))
        cells = z[:, 1:].reshape(self.steps + 2, self.n + 1, 37)
        assert np.all((cells[:, :, -2] > 0) & (cells[:, :, -2] < cells[:, :, -1]))
        self.cells = cells[: self.steps]
        self.ends = cells[self.steps :]
        self.chart = FlightChart(b(0), word=self.word, s=self.seam, k=self.k)

    def locate(self, z):
        tau = (z[self.k] - self.t0) / self.H
        if not abs(tau) < 1:
            return None
        count = 0
        for i, cell in enumerate(self.cells):
            t = (1 + tau) * self.steps - 2 * i - 1
            if abs(t) > 1:
                continue
            if not inside(cell, [b(0)] * 3 + [t], z):
                return None
            count += 1
        return tau if count else None

    def marker(self, row, record):
        assert row["inv"] == self.seam
        p = anchor(row, record)
        w = row["regions"][::2]
        assert len(w) == len(self.word)
        if self.seam == -1:
            w = w + [-v for v in w]
        x = p[:-1] + [z if j % 3 == 2 else -z for j, z in enumerate(p[:-1])]
        for i in range(len(w)):
            if (w[i:] + w[:i])[: len(self.word)] != self.word:
                continue
            y = x if self.seam == -1 else p[:-1]
            z = (y[6 * i :] + y[: 6 * i])[: self.n] + [p[-1]]
            tau = self.locate(z)
            if tau is not None:
                return tau, z, i
        raise ArithmeticError("marker absent from chart")

    def join(self):
        for i in range(1, self.steps):
            if glue(self.cells[i - 1], self.cells[i], 3, 1, False):
                continue
            t = self.t0 + self.H * (b(2) * i / self.steps - 1)
            q = basis([b(0)] * 3 + [b(1)])
            guess = [evaluate(row, q) for row in self.cells[i - 1]]
            z = self.chart.enclose(guess, T=t)
            assert inside(self.cells[i - 1], [b(0)] * 3 + [b(1)], z)
            assert inside(self.cells[i], [b(0)] * 3 + [b(-1)], z)

    def counts(self):
        a = b(9)
        m0 = -b(8) / 7

        def cover(cell, left, right, flights, depth):
            q = basis(self.fixed + [left.union(right)])

            @lru_cache(None)
            def val(j):
                row = cell[j]
                return evaluate(row, q) + b(0, row[-2])

            def hit(i):
                if i == self.n // 3:
                    return tuple(self.seam * v for v in hit(0))
                return self.word[i // 2], val(3 * i), val(3 * i + 1)

            beta = val(-1)
            assert 14 < beta < b("14.7")
            modes_pair = [
                modes(a, m, beta, outer)
                for m, outer in ((m0, False), (-b(5) / 7, True))
            ]
            failed = []
            counts = {}
            parts = 0
            for i in flights:
                side = self.word[i // 2] if i % 2 == 0 else 0
                try:
                    turns, crossings, cells = count_flight(
                        a,
                        m0,
                        b(3) * side / 2,
                        modes_pair[abs(side)],
                        hit(i),
                        hit(i + 1),
                        val(3 * i + 2),
                        side,
                        True,
                    )
                    counts[i] = (turns, crossings)
                    parts += cells
                except (ArithmeticError, AssertionError):
                    if depth >= 12:
                        raise
                    failed.append(i)
            if failed:
                mid = (left + right) / 2
                x, l = cover(cell, left, mid, failed, depth + 1)
                y, r = cover(cell, mid, right, failed, depth + 1)
                assert x == y
                counts.update(x)
                parts += l + r
            return counts, parts

        checks = 0
        first = None
        for cell in self.cells:
            counts, c = cover(cell, -b(1), b(1), range(self.n // 3), 0)
            checks += c
            assert first is None or first == counts
            first = counts
        factor = 2 if self.seam == -1 else 1
        turns, crossings = [sum(terms) * factor for terms in zip(*first.values())]
        assert turns % 2 == crossings % 2 == 0
        return turns // 2, crossings // 2, checks

    def certify(self, row, record):
        self.join()
        tau, x, pivot = self.marker(row, record)
        k, N, checks = self.counts()
        assert (k, N) == (record["peaks"], record["returns"])
        pairs = []
        for mark in (-1, 1):
            z = self.chart.enclose(x, m=mark)
            t = self.locate(z)
            assert t is not None
            assert (t - tau) * mark > 0
            pairs.append((z[-1], mark))
        (lo, lower), (hi, upper) = sorted(pairs)
        assert (lower, upper) == (-1, 1)
        assert lo < x[-1] < hi
        return {
            "id": row["id"],
            "mesh": self.steps,
            "pivot": pivot,
            "peaks": k,
            "returns": N,
            "checks": checks,
            "closure": self.seam,
            "beta_lower": lo.str(31),
            "lower_sign": lower,
            "beta_upper": hi.str(31),
            "upper_sign": upper,
            "width": (hi - lo).str(31),
        }


@lru_cache(None)
def settings(path):
    return {r["id"]: r for r in json.loads(path.read_text())}


def run(name, folder, roots):
    row = solve(*name.split("_")[::-1]) if "_" in name else settings(roots)[name]
    ctx.dps = 90
    line = Line(folder / (name + ".bin"))
    record = settings(ROOT / "results/chua-design/index.json")[name]
    return line.certify(row, record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument("--id", nargs="+")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    names = args.id or sorted(p.stem for p in args.folder.glob("*.bin"))
    assert names
    with ProcessPoolExecutor(args.jobs) as pool:
        print(
            json.dumps(
                list(
                    pool.map(partial(run, folder=args.folder, roots=args.roots), names)
                ),
                indent=2,
            )
        )
