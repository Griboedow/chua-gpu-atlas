"""Exclude degenerate voltage extrema and tangential returns over complete charts."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "research/chua_join"))
from barriers import MESH, PROOF_DPS, Barrier, data
from flight_bounds import modes
from line_windows import ROOT, b, basis, ctx, evaluate, settings
from repetitions import Sheet, controls


def exclude(a, h, c, mode, start, end, t, side):
    """A double root of one exponential plus a sinusoid has only one possible time."""
    r, s, w = mode
    x0, y0, _ = start
    x1, y1, _ = end
    v0 = a * y0 - h * x0
    v1 = a * y1 - h * x1
    x, y, z = start if side else end
    q = s * s + w * w
    L = (a * (r * y + z + x) - (1 + r) * h * x + q * (x - c)) / ((r - s) ** 2 + w * w)
    L0 = L if side else L * (-r * t).exp()
    L1 = L * (r * t).exp() if side else L
    ref = b(0) if side else t

    def test(turn):
        R = L * r if turn else L
        assert abs(R) > 0 and abs(r - s) > 0 and w > 0
        for j, (x, v, l) in enumerate([(x0, v0, L0), (x1, v1, L1)]):
            A = x - c - l
            B = (v - r * l - s * A) / w
            if turn:
                A, B = v - r * l, s * B - w * A
            amp = w * ((A**2 + B**2) / ((r - s) ** 2 + w * w)).sqrt()
            if not amp > 0:
                continue
            d = ((amp / abs(R)).log() + s * (ref - j * t)) / (r - s)
            u = d + ref
            if u > t or u < 0:
                return
            # With the same reference end for both modes, the time shift is exactly zero.
            theta = w * (d + (ref - j * t) if j == int(bool(side)) else d)
            phi = b.atan2(B, A) - theta - b.atan2(r - s, w) - (b.pi() if R > 0 else 0)
            if abs((phi / 2).sin()) > 0:
                return
            sn, cs = theta.sin_cos()
            Z = amp if R > 0 else -amp
            if (
                abs(A * cs + B * sn + Z) > 0
                or abs(w * (B * cs - A * sn) + (r - s) * Z) > 0
            ):
                return
        raise ArithmeticError("unresolved double root", turn, side)

    test(True)
    if not side:
        test(False)
    return 1 if side else 2


def visit(cell, s, r, word, seam):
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
        modes_pair = [
            modes(a, m, beta, outer)
            for m, outer in ((h / a - 1, False), (g / a - 1, True))
        ]
        failed = []
        parts = 0
        for i in flights:
            side = word[i // 2] if i % 2 == 0 else 0
            try:
                parts += exclude(
                    a,
                    h,
                    side * (1 - h / g),
                    modes_pair[abs(side)],
                    hit(i),
                    hit(i + 1),
                    val(3 * i + 2),
                    side,
                )
            except (ArithmeticError, AssertionError):
                if depth >= 18:
                    raise
                failed.append(i)
        if failed:
            axis = max(range(4), key=lambda j: float(r[j] * rad[j]) * [1, 2, 1, 0.1][j])
            rr = rad.copy()
            rr[axis] /= 2
            for sign in (-1, 1):
                y = mid.copy()
                y[axis] += sign * rr[axis]
                parts += work(y, rr, failed, depth + 1)
        return parts

    return work([b(0)] * 4, [b(1)] * 4, range(n), 0)


def verify(name, full, repeated, roots):
    ctx.dps = 50
    references = ROOT / "results/chua-classical"
    if name in MESH:
        arc = settings(references / "counts.json")[name]
        rows = data(roots)
        ctx.dps = PROOF_DPS
        br = Barrier(rows[name])
        mesh = MESH[name]
        seam = -1
        word = br.word
        r = [b(1) / m for m in mesh]
    else:
        if name in settings(references / "counts.json"):
            arc = settings(references / "counts.json")[name]
            folder = repeated
            seam = -1
        else:
            arc = settings(references / "windows.json")[name]
            folder = full
            seam = arc["closure"]
        sheet = Sheet(folder / (name + ".bin"), name, seam)
        mesh = sheet.mesh
        word = sheet.word
        r = sheet.rad
    checks = 0
    for idx in product(*(range(v) for v in mesh)):
        mid = [(2 * i + 1) * v - 1 for i, v in zip(idx, r)]
        if name in MESH:
            q, V, R, *_ = br.cell(mid, r)
            cell = [
                [x, *[V[i, k] for k in range(4)], *[b(0)] * 30, R[i], R[i]]
                for i, x in enumerate(q)
            ]
        else:
            cell = sheet.main[idx]
        checks += visit(cell, mid, r, word, seam)
    return {
        "id": name,
        "peaks": arc["peaks"],
        "returns": arc["returns"],
        "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("full", type=Path)
    parser.add_argument("--repeated", type=Path, required=True)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument("--id", nargs="+")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    names = args.id or sorted(
        [
            *settings(ROOT / "results/chua-classical/counts.json"),
            *settings(ROOT / "results/chua-classical/windows.json"),
        ]
    )
    with ProcessPoolExecutor(args.jobs) as pool:
        print(
            json.dumps(
                list(
                    pool.map(
                        partial(
                            verify,
                            full=args.full,
                            repeated=args.repeated,
                            roots=args.roots,
                        ),
                        names,
                    )
                ),
                indent=2,
            )
        )
