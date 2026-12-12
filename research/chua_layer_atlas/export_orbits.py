"""Export uniform full-period samples of the 34 reference orbits for display.

Divide each integer coordinate by scale. Row j is at time j*T/N after
an upward x=0 crossing. The last sample precedes closure by one step.
Use the separate certified diagrams for topology, never these samples.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.signal import find_peaks

from score import compare
from window import unpack

RESULTS = Path(__file__).resolve().parents[2] / "results"
SCALE = 10_000


def samples(row, ref, sign):
    model, p = unpack(row)
    durations = p[model.z + 2]
    A, _, _, c = model.mats(p[-1], durations)
    states = np.asarray(row["states"], float)
    displacement = states - c
    breaks = np.r_[0.0, np.cumsum(durations)]
    end = breaks[-1]
    period = end * (2 if model.inv == -1 else 1)
    if (
        abs(period - float(ref["period"])) > 1e-10
        or abs(p[-1] - float(ref["beta"])) > 1e-12
    ):
        raise ValueError(f"{row['id']} does not match the reference marker")

    def state(t):
        t = t % period
        local = t if t < end else t - end
        i = np.searchsorted(breaks, local, side="right") - 1
        xyz = c[i] + expm(A[i] * (local - breaks[i])) @ displacement[i]
        return xyz * (sign if t < end else -sign)

    n = max(360, 48 * ref["peaks"])
    step = period / n
    for j in range(n):
        if state(j * step)[0] <= 0 < state((j + 1) * step)[0]:
            phase = brentq(lambda t: state(t)[0], j * step, (j + 1) * step)
            break
    else:
        raise ValueError(f"{row['id']} has no detected upward crossing")
    points = np.rint([SCALE * state(phase + j * step) for j in range(n)]).astype(int)
    x = points[:, 0]
    # The endpoints are zero and just below zero. No maximum straddles the seam.
    if not (x[-1] < x[0] == 0 < x[1] and points[0, 1] > 0):
        raise ValueError(f"{row['id']} has a misplaced seam")
    if len(find_peaks(x)[0]) != ref["peaks"]:
        raise ValueError(f"{row['id']} samples lost a peak")
    if np.count_nonzero((x <= 0) & (np.roll(x, -1) > 0)) != ref["section_returns"]:
        raise ValueError(f"{row['id']} samples lost a section return")
    if model.inv == -1 and not np.array_equal(points[: n // 2], -points[n // 2 :]):
        raise ValueError(f"{row['id']} samples lost inversion symmetry")
    return points.tolist()


def load(path):
    return {r["id"]: r for r in json.loads(path.read_text())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots", type=Path, help="JSON array from seeds.py")
    parser.add_argument(
        "--archive", type=Path, default=RESULTS / "chua-layer-cards/cards.json"
    )
    parser.add_argument(
        "--cards", type=Path, default=RESULTS / "chua-layer-forecast/cards.json"
    )
    parser.add_argument(
        "--out", type=Path, default=RESULTS / "chua-layer-forecast/orbits.json"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("keep assertions enabled for score.compare")
    refs = json.loads(args.archive.read_text())["families"]
    roots = load(args.roots)
    scores = compare(refs, roots, load(args.cards))
    orbits = {}
    for ref in sorted(refs, key=lambda r: r["id"]):
        key = ref["id"]
        sign = -1 if key in scores["inverted"] else 1
        orbits[key] = samples(roots[key], ref, sign)
    if len(orbits) != 34:
        raise ValueError("expected 34 distinct reference cards")
    payload = (
        json.dumps({"scale": SCALE, "orbits": orbits}, separators=(",", ":")) + "\n"
    )
    args.out.write_text(payload)
    print(f"{len(orbits)} orbits, {len(payload)} bytes, inverted {scores['inverted']}")
