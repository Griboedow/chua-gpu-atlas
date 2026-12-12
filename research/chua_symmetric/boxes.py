"""Recompute polynomial tubes over a parameter box or fixed classical settings."""

import argparse
import json
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

# Trial meshes have no effect on the flight equations or the chart bounds.
MESHES = (
    (1, 1, 1, 1),
    (1, 2, 1, 1),
    (1, 3, 1, 1),
    (2, 3, 1, 1),
    (2, 5, 1, 1),
    (2, 6, 2, 1),
    (4, 12, 3, 2),
    (4, 12, 3, 3),
)


def meshes(name, line):
    if line:
        return [(1, 1, 1, 1)]
    if name in ("E05_CRLRRRLRLRLR", "S11_CRLRRRLRLRLR", "E05_CRLRRRLRLRLRLRLR"):
        return [(4, 12, 3, 3), (4, 12, 3, 4), (5, 14, 3, 4), (5, 16, 4, 5)]
    if name == "S08":
        return [(1, 2, 1, 2)]
    if name in ("E05", "S11") or len(name.partition("_")[2]) not in (5, 7, 9):
        return [*MESHES[:6], (3, 8, 2, 2), *MESHES[6:]]
    return MESHES


def verify(name, *, program, seeds, output):
    source = seeds / (name + ".seed")
    path = output / (name + ".bin")
    temp = output / f"{name}.{os.getpid()}.part"
    path.unlink(missing_ok=True)
    try:
        with source.open() as stream:
            next(stream)
            coeff = list(map(float, next(stream).split()))
        for mesh in meshes(name, not any(coeff[1:4])):
            command = [program, source, temp, *map(str, mesh)]
            run = subprocess.run(command, check=False, capture_output=True, text=True)
            if run.returncode == 0:
                temp.replace(path)
                count, _ratio, plus, minus, n_plus, n_minus, upper = run.stdout.split()
                return {
                    "id": name,
                    "mesh": list(mesh),
                    "cells": int(count),
                    "direction_plus": int(plus),
                    "direction_minus": int(minus),
                    "plus_cells": int(n_plus),
                    "minus_cells": int(n_minus),
                    "upper": upper,
                }
            if run.returncode != 1:
                break
        raise ArithmeticError(f"unverified chart {name}, mesh {mesh}\n{run.stderr}")
    finally:
        temp.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", type=Path)
    parser.add_argument("seeds", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--widths", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    available = {p.stem for p in args.seeds.glob("*.seed")}
    names = args.id or sorted(available)
    if not set(names) <= available:
        parser.error("every chart ID must match a seed in the input directory")
    if not names or len(set(names)) != len(names):
        parser.error("supply a nonempty list of distinct chart IDs")
    solve = partial(
        verify,
        program=args.program.resolve(),
        seeds=args.seeds,
        output=args.output,
    )
    with ProcessPoolExecutor(args.jobs) as pool:
        result = list(pool.map(solve, names))
    report = json.dumps(result, indent=2)
    if args.widths:
        args.widths.write_text(report + "\n")
    else:
        print(report)
