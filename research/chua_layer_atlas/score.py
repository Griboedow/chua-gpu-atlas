"""External scoring only. No historical coordinate is used in predicting a card."""

import argparse
import json
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_peak_search"))
from shooting import extrema

from window import unpack


def sampled_range(row):
    """Repeat the old 96-subdivision measurement from the predicted orbit.

    For a single occupied well, use the first zero on each central excursion
    as the sampling seam. For two wells, subdivide at zero crossings.
    """
    D, x = unpack(row)
    t = x[D.z + 2]
    A, _, _, eq = D.mats(x[-1], t)
    u = np.array(row["states"], float) - eq
    hits = []
    single = D.inv == 1 and len(set(D.reg[::2])) == 1
    for j, (a, duration, v) in enumerate(zip(A, t, u)):
        L, R = np.linalg.eig(a)
        coef = R[0] * np.linalg.solve(R, v)

        def value(h, j=j, L=L, coef=coef):
            return eq[j, 0] + (np.exp(L * h) @ coef).real

        times = [0] + [z for z, _ in extrema(a, v, duration)] + [duration]
        cuts = [
            brentq(value, l, h) for l, h in pairwise(times) if value(l) * value(h) < 0
        ]
        if single:
            cuts = cuts[:1]
        for l, h in zip([0] + cuts, cuts + [duration]):
            hits.extend(value(np.linspace(l, h, 97)[:, None]))
    if D.inv == -1:
        hits.extend([-h for h in hits])
    return np.array([min(hits), max(hits)])


def name(label):
    import re

    return sorted(re.sub(r"T\((\d+),(\d+)\) mirror", r"T(\1,-\2)", label).split(" # "))


def compare(archive, roots, cards):
    ctx.dps = 100
    matches = {}
    max_error = 0.0
    for ref in archive:
        i = ref["id"]
        r = cards[i]
        assert r["normalized"] and all(float(v) == 0 for v in r["offsets"])
        assert all(
            r[k] == ref[k]
            for k in ("peaks", "symmetric", "section_returns", "both_outer_regions")
        )
        for key in ("beta", "period"):
            assert arb(r[key]).overlaps(arb(ref[key])), (i, key)
        assert abs(
            arb(r["full_return"]["radius"])
            - arb(str(ref["full_return_spectral_radius"]))
        ) < arb("1e-14")
        # Select the historical member by signed voltage range alone.
        x = sampled_range(roots[i])
        errors = [
            max(abs((x if m["sign"] == 1 else -x[::-1]) - ref["x_range"]))
            for m in r["members"]
        ]
        assert sum(d < 1e-11 for d in errors) == 1, (i, errors)
        m = r["members"][np.argmin(errors)]
        assert name(m["knot"]) == name(ref["knot_type"]), (
            i,
            m["knot"],
            ref["knot_type"],
        )
        assert (
            arb(m["x_range"][0]) < ref["x_range"][0]
            and arb(m["x_range"][1]) > ref["x_range"][1]
        )
        matches[i] = m["sign"]
        max_error = max(max_error, min(errors))
    return {
        "matched": len(matches),
        "inverted": [k for k, v in matches.items() if v == -1],
        "max_sampled_range_error": max_error,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("roots", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument(
        "--archive",
        type=Path,
        default=Path(__file__).resolve().parents[2]
        / "results/chua-layer-cards/cards.json",
    )
    a = p.parse_args()

    def load(f):
        return {r["id"]: r for r in json.loads(f.read_text())}

    print(
        json.dumps(
            compare(
                json.loads(a.archive.read_text())["families"],
                load(a.roots),
                load(a.predictions),
            ),
            indent=2,
        )
    )
