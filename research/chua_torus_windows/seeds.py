"""Generate numerical shooting guesses for the alternating S08 windows."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import arb as b
from flint import ctx
from verify_torus import ROOT, code, guess, key, propose, system

sys.path.insert(0, str(ROOT / "research/chua_word_prediction"))
from lift import solve


def extend(row, N):
    """Repeat the closest pair of returns, then correct the multiplier to −1/2."""
    L = len(row["t"])
    assert 8 * N == L + 16
    j = min(
        range(8, L, 8),
        key=lambda j: abs(float(row["states"][j][1]) - float(row["states"][j - 8][1])),
    )
    seed = dict(row, id="S08_" + code(N))
    for k in ("t", "states", "regions"):
        v = row[k]
        seed[k] = v[:j] + v[j - 8 : j] * 2 + v[j:]
    X = guess(seed)
    n = len(X) - 1
    _, J, _ = system(X)
    p = propose(X, b(-0.5), [r[n].mid() for r in J])

    def fmt(x):
        return x.str(38, radius=False)

    return dict(
        seed,
        states=[
            [q[0], fmt(p[3 * i]), fmt(p[3 * i + 1])]
            for i, q in enumerate(seed["states"])
        ],
        beta=fmt(p[-1]),
        t=[fmt(x) for x in p[2:-1:3]],
        period=fmt(sum(p[2:-1:3])),
    )


def initial(N):
    return solve(code(N), "S08")


def run_chain(item):
    final, row = item
    chain = []
    with ctx.workdps(110):
        for N in range(final, 62, 2):
            row = extend(row, N)
            chain.append((N, row))
    return chain


def generate(orbits, jobs):
    orbits.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(jobs) as pool:
        records = dict(zip(range(4, 12), pool.map(initial, range(4, 12))))
        for chain in pool.map(run_chain, [(12, records[10]), (13, records[11])]):
            records.update(chain)
    for N, row in sorted(records.items()):
        (orbits / (key(N) + ".json")).write_text(json.dumps(row) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orbits", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    generate(args.orbits, args.jobs)
