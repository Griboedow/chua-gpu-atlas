"""Recover the signed braid of each alternating S08 marker from the flow."""

import argparse
import itertools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
for folder in ("chua_layer_atlas", "chua_word_prediction", "chua_torus_windows"):
    sys.path.insert(0, str(ROOT / "research" / folder))

from enclose import field
from flight_bounds import verify_flights
from model import blocks, name, order, transfer
from torus import action
from verify_torus import marker

if not __debug__:
    raise RuntimeError("Enable assertions for orbit and braid verification")


def word(N):
    if N < 4:
        raise ValueError("the alternating family starts at four upward returns")
    return "CRLRRR" + "LR" * (N - 3)


def orbit_path(folder, N):
    suffix = str((N - 1) // 2) if N % 2 else "e" + str((N - 2) // 2)
    return folder / (suffix + ".json")


def enclosed(row):
    """Fixed-decimal shooting proof, first hits and all x=0 counts."""
    X = marker(row)
    N = (len(X) - 1) // 24
    assert row["id"] == "S08_" + word(N)
    assert row["inv"] == 1 and len(X) == 24 * N + 1
    counts = verify_flights(X, X[-1], row["regions"][::2], 1, (0, 0, 0), details=True)
    assert (counts["peaks"], counts["returns"]) == (5 * N, N)
    return X


def section(X, j):
    """Bracket the crossing immediately before half-return j and normalize it."""
    # The preceding middle flight starts at x=-1 after sign normalization.
    start = (12 * j - 3) % (len(X) - 1)
    y, z, t = X[start : start + 3]
    side = (-1) ** j
    state = mat([[-1], [side * y], [side * z]])
    A, _ = field(X[-1], 0)
    # Newton selects a candidate point only. Strict opposite signs and the
    # already verified total number of crossings certify the actual root.
    time = b("0.4").mid()
    for _ in range(7):
        point = (A * time).exp() * state
        time = (time - point[0, 0] / (A * point)[0, 0]).mid()
    radius = b("1e-42")
    lo, hi = time - radius, time + radius
    assert 0 < lo < hi < t
    assert ((A * lo).exp() * state)[0, 0] < 0 < ((A * hi).exp() * state)[0, 0]
    hit = (A * lo.union(hi)).exp() * state
    assert hit[0, 0].contains(0) and hit[1, 0] > 0
    Y, Z = hit[1, 0], hit[2, 0]
    return -b("0.664") * Y - Z / 5, b("1.68") * Y - Z


def flips(model, physical):
    """Unordered pairs whose relative orders differ between two lists."""
    assert len(set(model)) == len(model) == len(physical)
    assert set(model) == set(physical)
    rank = {label: i for i, label in enumerate(physical)}
    return {
        tuple(sorted((u, v)))
        for i, u in enumerate(model)
        for v in model[i + 1 :]
        if rank[u] > rank[v]
    }


def pairs_back(pairs, length):
    return {tuple(sorted(((u - 1) % length, (v - 1) % length))) for u, v in pairs}


def cancellation(model_even, model_odd, even, odd):
    """Check the three set conditions in the order-change lemma."""
    size = 2 * len(even)
    V = flips(model_even, [i - 1 for i in model_odd])
    assert [i for i in reversed(model_odd)] == [(i - 1) % size for i in model_even]
    E = flips(model_even, even)
    O = flips(model_odd, odd)
    assert not E & V
    assert pairs_back(O, size) <= E | V
    assert pairs_back(E, size) <= O
    return len(E), len(O)


def braid(w, even, odd):
    """Check the order-change lemma and both Artin identities independently."""
    model_even, model_odd = [[i for i in order(w) if i % 2 == r] for r in (0, 1)]
    e, o = cancellation(model_even, model_odd, even, odd)
    n = len(even)
    assert len(w) == 2 * n
    R = transfer(even, [i - 1 for i in odd], 1)
    L = transfer(odd, [(i - 1) % (2 * n) for i in even], -1)
    qE = transfer(even, model_even, 1)
    qO = transfer(odd, model_odd, 1)
    assert (len(qE), len(qO)) == (e, o)
    R0, L0 = blocks(w)
    assert action(R + qO, n) == action(qE + R0, n)
    assert action(L + qE, n) == action(qO + L0, n)
    return {
        "even_order": even,
        "odd_order": odd,
        "even_disagreements": e,
        "odd_disagreements": o,
        "positive_crossings": len(R),
        "negative_crossings": len(L),
    }


def verified(row):
    with ctx.workdps(110):
        X = enclosed(row)
        N = (len(X) - 1) // 24
        P = [section(X, j) for j in range(2 * N)]
        if N >= 12:
            assert b("14.307912") < X[-1] < b("14.307922")
            assert all(
                b("-0.072661") < a < b("-0.066924")
                and b("0.840810") < h < b("0.840859")
                for a, h in P
            )
        even, odd = [sorted(range(r, 2 * N, 2), key=lambda i: P[i][0]) for r in (0, 1)]
        gaps = [
            P[v][0] - P[u][0]
            for labels in (even, odd)
            for u, v in itertools.pairwise(labels)
        ]
        assert all(gap > 0 for gap in gaps)
        margin = 0
        while not all(gap > b(10) ** (-margin) for gap in gaps):
            margin += 1
        w = word(N)
        p = N // 2
        q = N if N % 2 else N - 1
        label = f"T({p},-{q})"
        assert label == name(w)
        return {
            "returns": N,
            "knot": label,
            "beta": row["beta"],
            "gap_above": f"1e-{margin}",
            "proof": "polygon" if N < 12 else "twist",
            **braid(w, even, odd),
        }


def check_original(rows):
    """For N=4,..,11 the knot evidence is the original polygon proof."""
    design = {
        r["id"]: r
        for r in json.loads((ROOT / "results/chua-design/index.json").read_text())
    }
    labels = json.loads(
        (ROOT / "results/chua-extended-knots/diagrams.json").read_text()
    )
    for row in rows:
        key = row["id"]
        N = len(row["t"]) // 8
        if N >= 12:
            continue
        r = design[key]
        assert row["beta"] == r["beta"]
        assert row["states"][0] == [r["x"], r["y"], r["z"]]
        assert r["knot"] == labels[key]["knot"] == name(word(N))
        assert labels[key]["sign"] == 1 and r["returns"] == N


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orbits", type=Path, required=True)
    parser.add_argument("--returns", nargs="+", type=int, default=range(4, 62))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    rows = [json.loads(orbit_path(args.orbits, N).read_text()) for N in args.returns]
    check_original(rows)
    with ProcessPoolExecutor(args.jobs) as pool:
        proofs = list(pool.map(verified, rows))
    assert [d["returns"] for d in proofs] == list(args.returns)
    print(json.dumps(proofs, separators=(",", ":")))
