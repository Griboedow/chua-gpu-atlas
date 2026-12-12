"""Identify the parent orbit at the upper endpoint of each doubled word."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
from pathlib import Path

from verify_doubled import (
    ROOT,
    b,
    certify,
    ctx,
    identity,
    intermediate_records,
    projected,
    records,
)

sys.path.insert(0, str(ROOT / "research/chua_classical"))
from line_windows import Line
from repetitions import Sheet, inside


def contains(sheet, z):
    p = [-b(1), -b(1) / 21, -b(5) / 7]
    T = sheet.coef[0] + sum(c * v for c, v in zip(sheet.coef[1:4], p))
    p.append((z[sheet.k] - T) / sheet.coef[-1])
    if not abs(p[3]) < 1:
        return False
    found = False
    for index in product(*(range(v) for v in sheet.mesh)):
        xi = [(1 + t) * n - 2 * j - 1 for t, n, j in zip(p, sheet.mesh, index)]
        if any(abs(t) > 1 for t in xi):
            continue
        if not inside(sheet.main[index], xi, z):
            return False
        found = True
    return found


def unique(left, right, word):
    """Exclude any other root on the convex hull of two known solutions."""
    z = [u.union(v) for u, v in zip(left, right, strict=True)]
    _, J, _ = projected(z, word, 1, b(-1), rotate=True)
    C = J.mid().inv().mid()
    n = len(z)
    E = identity(n) - C * J
    return all(sum(abs(E[i, j]) for j in range(n)) < 1 for i in range(n))


def check(row, points, lines, sheets):
    name = row["id"]
    base, code = name.split("_")
    code = code[: len(code) // 2]
    parent = base if code == "C" else base + "_" + code
    z = list(map(b, row["parent"]))
    word = row["word"][: len(row["word"]) // 2]
    s = (-1) ** len(code)
    if parent in points:
        other = points[parent]
        assert word == other["word"] and s == 1
        method = "common root"
        lower = list(map(b, other["lower"]))

        assert unique(z, lower, word)
    elif len(code) == 5:
        method = "symmetric chart"
        sheet = Sheet(sheets / (parent + ".bin"), parent)
        assert word == sheet.word and s == -1

        assert contains(sheet, z)
    else:
        method = "classical chart"
        line = Line(lines / (parent + ".bin"))
        assert word == line.word and s == line.seam

        assert line.locate(z) is not None

    return {"child": name, "parent": parent, "proof": method, "shift": 0, "sign": 1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lines", type=Path, required=True)
    parser.add_argument("--sheets", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--intermediate", action="store_true", help="verify the six additional CR links"
    )
    args = parser.parse_args()
    inputs = records()
    if args.intermediate:
        inputs = [
            r for r in inputs if r["id"].endswith("_CRLR")
        ] + intermediate_records()
    with ProcessPoolExecutor(args.jobs) as pool:
        points = {
            r["id"]: r for r in pool.map(partial(certify, endpoints=True), inputs)
        }
    ctx.dps = 75
    rows = [
        check(r, points, args.lines, args.sheets)
        for name, r in points.items()
        if args.intermediate or not name.endswith("_CRLR")
    ]
    assert len(rows) == (6 if args.intermediate else 18)
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
