"""Reconstruct the numerical seeds, then independently enclose every flight."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import arb as R
from flint import arb_mat as Mat
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from enclose import certify, field


def pack(row):
    """Only the first hit needs full coordinates. Times are approximate."""
    return {
        "K": row["peaks"],
        "beta": row["beta"],
        "inv": row["inv"],
        "sides": "".join("+" if s > 0 else "-" for s in row["regions"][::2]),
        "yz": row["states"][0][1:],
        "dt": [round(float(t) * 10_000) for t in row["t"]],
        "seed": [row["seed_beta"], row["seed_y"]],
        "attempts": row["attempts"],
    }


def reconstruct(row):
    ctx.dps = 190
    inv = row["inv"]
    assert inv in (1, -1) and set(row["sides"]) <= {"+", "-"}
    signs = [1 if s == "+" else -1 for s in row["sides"]]
    assert signs and len(row["dt"]) == 2 * len(signs)
    ends = signs + [inv * signs[0]]
    matrices = {s: field(R(row["beta"]), s) for s in (-1, 0, 1)}
    yz = list(map(R, row["yz"]))
    starts, times = [], []
    # These midpoint iterations only supply guesses for the interval proof.
    for i, dt in enumerate(row["dt"]):
        side = signs[i // 2]
        A, c = matrices[side if i % 2 == 0 else 0]
        dest = ends[(i + 1) // 2]
        v = Mat(3, 1, [side, *yz]) - c
        t = R(dt) / 10_000
        for _ in range(10):
            w = (A * t).exp() * v
            dx = w[0, 0] + c[0, 0] - dest
            if abs(dx) < R("1e-170"):
                break
            t = (t - dx / (A * w)[0, 0]).mid()
        else:
            raise ArithmeticError("Could not reconstruct a seed time")
        starts.append(yz)
        times.append(t)
        yz = [(w[j, 0] + c[j, 0]).mid() for j in (1, 2)]
    return signs, starts, times


def verify(row):
    signs, starts, times = reconstruct(row)
    inv = row["inv"]
    proof = certify(
        {"code": signs, "symmetric": inv == -1},
        {"beta": row["beta"], "starts_yz": starts, "times": times},
        qr="1e-92",
        br="1e-155",
    )
    assert proof["full_period_x_maxima"] == row["K"]
    return proof


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    p.add_argument("K", nargs="*", type=int)
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    data = [json.loads(s) for s in args.file.read_text().splitlines() if s]
    if args.K:
        data = [r for r in data if r["K"] in args.K]
        assert set(args.K) == {r["K"] for r in data}
    assert data and len(data) == len({r["K"] for r in data})
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        for proof in executor.map(verify, data):
            print(json.dumps(proof), flush=True)
