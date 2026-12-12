"""Search for attracting Chua cycles by full-period voltage peak count."""

import argparse
import ctypes as ct
import json
import sys
from pathlib import Path

import numpy as np
from flint import arb as R
from flint import arb_mat as Mat
from flint import ctx
from shooting import Solve, flight_checks
from verify import pack, verify

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "chua_word_prediction"))
from polish import equations


def shots(nb, ny, steps):
    b, y = np.meshgrid(np.linspace(14.1, 14.55, nb), np.linspace(-0.414, -0.145, ny))
    b = b.ravel()
    y = y.ravel()
    A = np.zeros((nb, 3, 3))
    A[:] = [[-18 / 7, 9, 0], [1, -1, 1], [0, 0, 0]]
    A[:, 2, 1] = -b[:nb]
    L, V = np.linalg.eig(A.transpose(0, 2, 1))
    w = V[np.arange(nb), :, L.real.argmin(axis=1)].real
    w = np.tile(w, (ny, 1))
    z = (0.5 * w[:, 0] - y * w[:, 1]) / w[:, 2] - 1.5
    init = np.ascontiguousarray(np.array([b, y, z]).T)
    res = np.zeros((len(y), steps, 8))
    lib = ct.CDLL(str(here / "count.so"))
    lib.shoot.argtypes = [ct.c_int, ct.c_int, ct.c_void_p, ct.c_void_p]
    lib.shoot.restype = None
    lib.shoot(len(y), steps, init.ctypes.data, res.ctypes.data)
    return init, res


def sample(K, nb, ny, steps):
    # Each record starts at +1 and ends on the inner-bound return at +1
    # (full cycle) or -1 (half cycle). Column 1 holds the cumulative number
    # of extrema, including the central flights.
    init, res = shots(nb, ny, steps)
    mask = np.array([k in K for k in range(max(K) + 1)])
    ret = {k: [] for k in K}
    for j in range(steps):
        r = res[:, j]
        i = r[:, 0].astype(int)
        k = r[:, 1].astype(int) // np.where(i == -1, 1, 2)
        cand = np.where((i != 0) & (k <= max(K)) & (mask[np.minimum(k, max(K))]))[0]
        if len(cand) == 0:
            continue
        dist = np.linalg.norm(
            (init[cand, 1:] - r[cand, 6:8] * i[cand, None]) * [1.0, 0.25], axis=1
        )
        for kk in np.unique(k[cand]):
            q = np.flatnonzero(k[cand] == kk)
            keep = q[np.argsort(dist[q])[:500]]
            ret[kk].extend((float(dist[h]), int(cand[h]), j + 1) for h in keep)
    return init, res, ret


def prepare(init, res, i, n):
    r = res[i, :n]
    sides = r[:, 0].astype(int)
    regs = np.stack([sides, sides * 0], axis=1).ravel()
    states = np.repeat(sides, 2)
    ts = np.stack([r[:, 5], np.roll(r[:, 4], -1)], axis=1).ravel()
    D = Solve((regs, states, ts, sides[-1]))
    Q = np.stack([r[:, 2:4], r[:, 6:8]], axis=1).reshape(-1, 2)
    return D, np.r_[np.c_[Q, ts].ravel(), init[i, 0]]


def solve(k, init, res, targets, limit=20):
    tested = 0
    for diff, i, n in sorted(targets):
        if tested >= limit:
            break
        o = res[i, :n]
        # Reject near repeats/inverted repeats with proper subperiod.
        if n > 1:
            same = abs(o[:-1, 6:8] * o[:-1, 0, None] - init[i, 1:]).max(axis=1)
            if np.min(same) < min(0.002, diff):
                continue
        D, seed = prepare(init, res, i, n)
        tested += 1
        try:
            v, r, _ = D.refine(seed, 12)
            if not r < 1e-9 or not 14.1 <= v[-1] <= 14.55:
                continue
            _, p = flight_checks(D, v)
            if p != k:
                continue
            return {
                "beta": float(v[-1]),
                "inv": int(D.inv),
                "regions": D.reg.tolist(),
                "states": np.c_[D.s, v[D.z], v[D.z + 1]].tolist(),
                "t": v[D.z + 2].tolist(),
                "peaks": int(p),
                "seed_beta": float(seed[-1]),
                "seed_y": float(init[i, 1]),
                "attempts": tested,
            }
        except (ValueError, np.linalg.LinAlgError, ArithmeticError):
            continue


def blocksolve(J, F, n, inv):
    # Solve J dx = F. Eliminate dt via terminal x equation, then propagate
    # a 2-by-4 affine transformation of first dy,dz and db to next hit.
    h = 3 * n
    q = Mat(2, 4, [1, 0, 0, 0, 0, 1, 0, 0])
    stored = []
    r = Mat(1, 4, [0, 0, J[h, h], -F[h, 0]])
    for i in range(n):
        k = 3 * i
        z = Mat(3, 2, [J[k + j, k + col] for j in range(3) for col in range(2)]) * q
        for j in range(3):
            z[j, 2] += J[k + j, h]
            z[j, 3] -= F[k + j, 0]
        u = Mat(1, 4, [-z[0, col] / J[k, k + 2] for col in range(4)])
        r = r + u * J[h, k + 2]
        stored.append((q, u))
        q = Mat(
            2,
            4,
            [
                z[j, col] + J[k + j, k + 2] * u[0, col]
                for j in (1, 2)
                for col in range(4)
            ],
        )
        if i == n - 1:
            q = q * inv
    q[0, 0] -= 1
    q[1, 1] -= 1
    A = Mat(
        3,
        3,
        [q[j, col] for j in range(2) for col in range(3)]
        + [r[0, col] for col in range(3)],
    )
    sol = A.mid().solve(Mat(3, 1, [-q[0, 3], -q[1, 3], -r[0, 3]]).mid())
    v = Mat(4, 1, [*sol.entries(), 1])
    dx = []
    for q, u in stored:
        dx.extend((q * v).entries() + (u * v).entries())
    return dx + [sol[2, 0]]


def polish(row, nit=8):
    word = row["regions"][::2]
    inv = row["inv"]
    lam = R(-inv) / 2
    ctx.dps = max(230, 170 + len(word) * 2)
    p = []
    for (_, y, z), t in zip(row["states"], row["t"]):
        p += list(map(R, [y, z, t]))
    p.append(R(row["beta"]))
    for _ in range(nit):
        F, J, _ = equations(p, word, lam, inv)
        if all(abs(f) < R("1e-152") for f in F.entries()):
            break
        dx = blocksolve(J.mid(), F.mid(), len(word) * 2, inv)
        p = [(v - dx[i]).mid() for i, v in enumerate(p)]
    else:
        raise ArithmeticError("Refinement failed")

    def val(x):
        return x.str(175, radius=False)

    r = dict(
        row,
        beta=val(p[-1]),
        states=[
            [s[0], val(p[3 * i]), val(p[3 * i + 1])]
            for i, s in enumerate(row["states"])
        ],
        t=list(map(val, p[2::3])),
    )
    return r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("K", type=int, nargs="+")
    parser.add_argument("--nb", type=int, default=101)
    parser.add_argument("--ny", type=int, default=301)
    parser.add_argument("--steps", type=int, default=110)
    parser.add_argument("--limit", type=int, default=40)
    parser.add_argument("--out", type=Path, default=Path("new-peaks.jsonl"))
    a = parser.parse_args()
    if min(a.K) < 1 or min(a.steps, a.limit) < 1 or min(a.nb, a.ny) < 2:
        parser.error(
            "Positive counts and at least two grid nodes per axis are required"
        )
    requested = sorted(set(a.K))
    init, res, pool = sample(set(requested), a.nb, a.ny, a.steps)
    missing = []
    with a.out.open("w") as stream:
        for k in requested:
            candidate = solve(k, init, res, pool[k], a.limit)
            if candidate is None:
                missing.append(k)
                continue
            try:
                row = pack(polish(candidate))
                verify(row)
            except (ArithmeticError, AssertionError, ValueError) as err:
                print(k, repr(err))
                missing.append(k)
                continue
            print(k, row["beta"], flush=True)
            print(json.dumps(row, separators=(",", ":")), file=stream, flush=True)
    if missing:
        raise SystemExit(f"Unresolved {missing}")


if __name__ == "__main__":
    main()
