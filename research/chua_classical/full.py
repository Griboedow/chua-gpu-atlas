"""Attach complete four-control charts to independently verified classical arcs."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
from pathlib import Path

from line_windows import ROOT, Line, b, basis, ctx, evaluate, inside, settings
from repetitions import Sheet


def transfer(line, sheet):
    """Match at the central duration. Both sections then agree on the entire overlap."""
    assert line.k == sheet.k and line.word == sheet.word and line.seam == sheet.seam
    assert line.steps == 1
    # Guard against replacing *both* cubes by a different same-length pair.
    # This sanity check only supplements the marker proof in line_windows.
    record = settings(ROOT / "results/chua-classical/windows.json")[sheet.name]
    beta = line.cells[0][-1]
    hull = evaluate(beta, basis([b(0)] * 3 + [b(0, 1)])) + b(0, beta[-2])
    if not all(hull.contains(b(record[key])) for key in ("beta_lower", "beta_upper")):
        raise ValueError(f"Classical enclosure does not match {sheet.name}")
    p = [b(-1), -b(1) / 21, -b(5) / 7]
    t0 = sheet.coef[0] + sum(c * v for c, v in zip(sheet.coef[1:4], p))
    assert abs(t0 - line.t0) + abs(line.H) < abs(sheet.coef[4])
    assert line.H * sheet.coef[4] > 0
    p.append((line.t0 - t0) / sheet.coef[4])
    q = [b(z[0]) for z in line.cells[0]]
    u = [x + b(0, z[-2]) for x, z in zip(q, line.cells[0])]
    found = 0
    refined = False
    for index in product(*(range(v) for v in sheet.mesh)):
        xi = [(1 + t) * n - 2 * j - 1 for t, n, j in zip(p, sheet.mesh, index)]
        if any(abs(t) > 1 for t in xi):
            continue
        cell = sheet.main[index]
        if not inside(cell, xi, u):
            if not refined:
                u = line.chart.enclose(q, T=line.t0)
                assert inside(line.cells[0], [b(0)] * 4, u)
                refined = True
            assert inside(cell, xi, u)
        found += 1
    assert found
    return refined


def run(name, folder, arcs):
    ctx.dps = 75
    line = Line(arcs / (name + ".bin"))
    sheet = Sheet(folder / (name + ".bin"), name, line.seam)
    refined = transfer(line, sheet)
    checks = sheet.proof(boundary_anchor=False)
    checks["transfer_refined"] = refined
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--arcs", type=Path, required=True)
    parser.add_argument("--id", nargs="+")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    names = args.id or sorted(p.stem for p in args.folder.glob("*.bin"))
    assert names
    with ProcessPoolExecutor(args.jobs) as pool:
        print(
            json.dumps(
                list(pool.map(partial(run, folder=args.folder, arcs=args.arcs), names)),
                indent=2,
            )
        )
