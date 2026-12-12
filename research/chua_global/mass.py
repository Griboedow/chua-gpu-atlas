"""Check the contribution of every marked section root to the counting integral."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_separation"))
from words import b, certify, ctx, cycle, expand, mat, propagate, unpack_witness


def hits(r, A, X, t):
    """Enclose outward crossings on the affine flight, relative to its equilibrium."""
    count = int(float(t) * 60) + 1
    step = t / count
    E = (A * step).exp()
    U = X
    for i in range(count):
        V = E * U
        if r * U[0, 0] < 0 and r * V[0, 0] > 0:
            s = step * b(0.5, 0.5)
            for _ in range(10):
                velocity = (A * propagate(A, U, s))[0, 0]
                assert r * velocity > 0
                refined = s.mid() - propagate(A, U, s.mid())[0, 0] / velocity
                s = s.intersection(refined)
                if s.rad() < b("1e-116" if ctx.dps >= 270 else "1e-82"):
                    break
            assert s.rad() < b("1e-55")
            yield i * step + s
        U = V


def one(args):
    record, expected = args
    ctx.dps = 190
    row = expand(record)
    seg, cert = cycle(row)
    assert cert["status"] == "passed"
    if expected["J"] >= 170:
        # Long products amplify even the tiny flight uncertainties.
        # Contract again at higher precision inside the original witness.
        ctx.dps = 270
        witness = []
        new = certify(
            {"code": row["regions"][::2], "symmetric": row["inv"] == -1},
            {
                "starts_yz": [x[1:] for x in row["states"]],
                "times": row["t"],
                "beta": row["beta"],
            },
            qr="1e-123",
            br="1e-206",
            witness=witness,
        )
        assert new["status"] == "passed"
        smaller = unpack_witness(row, witness)
        assert len(seg) == len(smaller)
        for (_, _, c, X, _), (_, _, d, Y, _) in zip(seg, smaller):
            assert all((X + c)[k, 0].contains((Y + d)[k, 0]) for k in (1, 2))
        seg = smaller
    if row["inv"] == -1:
        seg = seg + [(-r, A, -c, -X, t) for r, A, c, X, t in seg]
    I = mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])

    def evolution(A, t):
        return (A * t).exp(), ((I * A.trace() - A) * t).exp()

    E = [evolution(A, t) for _, A, _, _, t in seg]

    def compose(u, v):
        # Forward and adjugate products run in opposite orders.
        return u[0] * v[0], v[1] * u[1]

    @lru_cache(maxsize=256)
    def balanced(lo, hi):
        if hi - lo == 0:
            return I, I
        if hi - lo == 1:
            return E[lo]
        j = (lo + hi) // 2
        return compose(balanced(j, hi), balanced(lo, j))

    log_volume = sum(A.trace() * t for _, A, _, _, t in seg)
    J = expected["J"]
    mass = b(0)
    count = 0
    for i, (r, A, c, X, t) in enumerate(seg):
        if r:
            assert c[0, 0].contains(r * b(3) / 2)
            for s in hits(r, A, X, t):
                assert 0 < s < t
                Y = propagate(A, X, s)
                v = A * Y
                assert Y[0, 0].contains(0) and r * v[0, 0] > 0
                # Ordered product from this mark to itself. Do not invert a
                # long fundamental matrix, whose determinant may be tiny.
                M, N = compose(
                    evolution(A, s),
                    compose(
                        compose(balanced(0, i), balanced(i + 1, len(seg))),
                        evolution(A, t - s),
                    ),
                )
                L = M - I
                assert L.det().contains(0)
                det = mat(
                    3, 3, [z for k in range(3) for z in [L[k, 1], L[k, 2], v[k, 0]]]
                ).det()
                minor = ((N + M + I * (1 - M.trace())) * v)[0, 0]
                det = det.intersection(minor)
                margin = 2 - M.trace() + M.det().intersection(log_volume.exp())
                weight = r * 9 * Y[1, 0] * margin / (abs(det) * J)
                assert (
                    margin > 0
                    and weight.contains(b(1) / J)
                    and weight.rad() < b("1e-18")
                ), (row["id"], i, margin.str(8), det.str(8), weight.str(32), J)
                count += 1
                mass += weight
    # The published count is an independent completeness check. Each
    # bracket above is disjoint and contains exactly one outward hit.
    assert count == J and mass.contains(1) and abs(mass - 1) < b("1e-15")
    return {"id": row["id"], "outward": count, "mass": mass.str(27)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--id", nargs="+")
    a = p.parse_args()
    words = json.loads((ROOT / "results/chua-separation/words.json").read_text())
    rows = [
        json.loads(line)
        for line in (ROOT / "results/chua-peak-search/peaks.jsonl")
        .read_text()
        .splitlines()
    ]
    targets = [
        (r, words["K" + str(r["K"])])
        for r in rows
        if not a.id or "K" + str(r["K"]) in a.id
    ]
    assert len(targets) == (len(set(a.id)) if a.id else 115)
    with ProcessPoolExecutor(a.jobs) as pool:
        result = list(pool.map(one, targets))
    print(json.dumps(result, indent=2))
