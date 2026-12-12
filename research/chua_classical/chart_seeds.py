"""Numerical duration charts for the classical line or full lossless control box.

The output of this step contains starting values only. Use boxes.cpp with
CHUA_CLASSICAL_LINE for the line or without the flag for the full box.
Both require independent physical verification.
"""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research"))
from chua_symmetric.seeds import C0, centerwindow, fit_chart, sol

BASES = ("S08", "S11", "E05")


def target_names():
    """Exclude the full-box charts and the separate doubling candidates."""
    out = list(BASES)
    rows = json.loads((ROOT / "results/chua-design/words.json").read_text())
    for row in rows:
        base, word = row["id"].split("_")
        n = len(word)
        if base not in BASES:
            raise ValueError(f"Unknown chart {base}")
        if n in (5, 7, 9):
            continue
        if n % 2 == 0 and word[1 : n // 2] == word[n // 2 + 1 :]:
            continue
        out.append(row["id"])
    return out


def base_point(row):
    """Align the signed four-flight seed with positive, positive exterior visits."""
    assert row["inv"] == -1 and len(row["t"]) == 4
    states = np.array(row["states"], dtype=float)
    times = np.array(row["t"], dtype=float)
    if row["id"] != "S08":
        states = np.vstack([states[2:], -states[:2]])
        times = np.roll(times, -2)
    assert np.all(states[:, 0] == -1)
    return np.r_[np.c_[-states[:, 1:], times].flatten(), float(row["beta"])]


def generate(name, roots, folder, full):
    if name in BASES:
        base, word = name, "C"
        marker = base_point(roots[name])
    else:
        base, word = name.split("_")
        marker = None
    if full:
        # Choose a narrower time range for sheets with large curvature.
        scales = {
            "E05_CRLRRRLRLRLR": 1.6,
            "S11_CRLRRRLRLRLR": 1.6,
            "E05_CRLRRRLRLRLRLRLR": 2.25,
        }
        if name in scales:
            return fit_chart(name, folder, marker, width_floor=0, scale=scales[name])[0]
        return fit_chart(name, folder, marker)[0]
    k, _, z, _, _, lower, upper = centerwindow(base, word, marker)
    span = upper[k] - lower[k]
    h = np.copysign(max(0.00002, 0.65 * abs(span)), span)
    t = (lower[k] + upper[k]) * 0.5
    x, _, c = sol(C0, z, k, t)
    # Same file format as the full boxes. Only the duration varies.
    coefficients = [t, 0, 0, 0, h]
    tangent = np.zeros((len(x), 4))
    tangent[:, 3] = c[:, -1] * h
    with (folder / (name + ".seed")).open("w") as stream:
        print(len(x), k, file=stream)
        for row in (coefficients, x, *tangent):
            print(*(format(t, ".17g") for t in row), file=stream)
    return name


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--roots", type=Path, required=True)
    parser.add_argument(
        "--full", action="store_true", help="fit over all three additional controls"
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+")
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    targets = target_names()
    names = args.id or targets
    if not set(names) <= set(targets) or len(names) != len(set(names)):
        parser.error("Use distinct classical chart IDs")
    roots = {
        row["id"]: row
        for row in json.loads(args.roots.read_text())
        if row["id"] in BASES
    }
    run = partial(generate, roots=roots, folder=args.folder, full=args.full)
    with ProcessPoolExecutor(args.jobs) as pool:
        for record in pool.map(run, names):
            print(record, flush=True)
