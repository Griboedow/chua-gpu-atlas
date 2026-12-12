"""Count peaks and upward zero crossings on the classical slices of the 129 charts."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

# isort: split
from line_windows import ROOT, Line, b, ctx, settings

# isort: split
# line_windows sets up the shared paths for the proof routines.
from barriers import MESH, PROOF_DPS, Barrier, data
from repetitions import Sheet


def restrict(mesh):
    p = (b(-1), -b(1) / 21, -b(5) / 7)
    index = [0, int(10 * mesh[1] // 21), int(mesh[2] // 7)]
    fixed = [(1 + t) * n - 2 * j - 1 for t, n, j in zip(p, mesh, index)]
    assert fixed[0] == -1 and all(abs(x) < 1 for x in fixed[1:])
    return index, fixed


class Slice:
    counts = Line.counts

    def __init__(self, name, folder, roots):
        if name in MESH:
            rows = data(roots)
            ctx.dps = PROOF_DPS
            br = Barrier(rows[name])
            mesh = MESH[name]
            idx, self.fixed = restrict(mesh)
            self.seam = -1
            self.word = br.word
            self.n = br.n
            self.cells = []
            r = [b(1) / m for m in mesh]
            for j in range(mesh[-1]):
                s = [(2 * i + 1) * v - 1 for i, v in zip([*idx, j], r)]
                q, V, R, *_ = br.cell(s, r)
                self.cells.append(
                    [
                        [x, *[V[i, k] for k in range(4)], *[b(0)] * 30, R[i], R[i]]
                        for i, x in enumerate(q)
                    ]
                )
        else:
            ctx.dps = 75
            sheet = Sheet(folder / (name + ".bin"), name)
            idx, self.fixed = restrict(sheet.mesh)
            self.seam = sheet.seam
            self.word = sheet.word
            self.n = sheet.n
            self.cells = sheet.main[tuple(idx)]


def run(name, folder, roots):
    k, N, checks = Slice(name, folder, roots).counts()
    record = settings(ROOT / "results/chua-design/index.json")[name]
    assert (k, N) == (record["peaks"], record["returns"])
    return {"id": name, "peaks": k, "returns": N, "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument("--id", nargs="+")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    names = args.id or sorted(
        [*MESH, *settings(ROOT / "results/chua-symmetric/barriers.json")]
    )
    with ProcessPoolExecutor(args.jobs) as pool:
        print(
            json.dumps(
                list(
                    pool.map(partial(run, folder=args.folder, roots=args.roots), names)
                ),
                indent=2,
            )
        )
