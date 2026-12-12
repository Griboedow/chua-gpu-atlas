"""Global homotopy obstruction for a sink and the two outer separatrices."""

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
for sub in ("chua_infinite_components", "chua_layer_atlas", "chua_word_prediction"):
    sys.path.insert(0, str(ROOT / "research" / sub))
from enclose import certify, field, norm, propagate
from escape import axes
from isotopy import unpack_witness
from lift import solve
from peak_windows import expand

if not __debug__:
    raise RuntimeError("Enable assertions for the interval proofs")

D = 10**13
U = 200 + 143 + 106


def point(X):
    return tuple(int((z.mid() * D).floor().unique_fmpz()) for z in X.entries())


def error(X, p):
    return max((z - b(y) / D).abs_upper() for z, y in zip(X.entries(), p))


def shell(X, a):
    """Integer vertex, upper bound at vertex, curvature remainder on next edge."""
    p = point(X)
    return p, error(X, p).upper(), a.upper()


def close(samples):
    edges = []
    for i, (p, u, r) in enumerate(samples):
        q, v, _ = samples[(i + 1) % len(samples)]
        delta = int(((max(u, v) + r) * D).upper().ceil().unique_fmpz())
        assert delta >= 0
        edges.append((p, q, delta))
    return edges


def cycle(row, witness=None):
    """Enclose the sink on the exact decimal beta used in the design table."""
    arcs = [] if witness is None else witness
    word = row["regions"][::2]
    inv = row["inv"]
    mode = inv == -1
    peak = row["id"].startswith("K")
    cert = certify(
        {"code": word, "symmetric": mode},
        {
            "starts_yz": [x[1:] for x in row["states"]],
            "times": row["t"],
            "beta": row["beta"],
        },
        qr="1e-92" if peak else "1e-62",
        br="1e-155" if peak else "1e-85",
        witness=arcs,
    )
    return unpack_witness(row, arcs), cert


def sample_orbit(segments, inv, rate):
    out = []
    hits = []
    with ctx.workdps(55):
        for r, A, c, X, t in segments:
            n = max(1, int(rate * float(t)) + 1)
            h = t / n
            assert h > 0 and h < b(1) / 25
            E = (A * h).exp()
            A2 = A * A
            for _ in range(n):
                rem = norm(A2 * X) * h * h / 4
                out.append(shell(X + c, rem))
                Y = E * X
                if r:
                    assert c[0, 0].contains(r * b(3) / 2)
                    lo, hi = X[0, 0] * r, Y[0, 0] * r
                    if (lo.union(hi) + b(0, rem)).contains(0):
                        # X and Y are measured from the outer equilibrium.
                        speed = (A * propagate(A, X, h * b(0.5, 0.5)))[0, 0]
                        assert not speed.contains(0)
                        assert not lo.contains(0) and not hi.contains(0)
                        if lo < 0 and hi > 0:
                            assert r * speed > 0
                            hits.append("R" if r == 1 else "L")
                X = Y
    if inv == -1:
        out.extend([(tuple(-x for x in p), e, r) for p, e, r in out])
        hits.extend(["R" if g == "L" else "L" for g in hits])
    return close(out), rotate("".join(hits))


def obstacle(beta, rate=100):
    """The right-hand closed curve follows the backward stable separatrix."""
    with ctx.workdps(60):
        _, _, _, start, tip = axes(b(9), beta, -b(9) / 7, b(18) / 7)
        X = mat(3, 1, start)
        tip = mat(3, 1, tip)
        out = []
        h = b(1) / rate
        assert h < b(1) / 25 and rate % 5 == 0
        fields = {r: field(beta, r) for r in [-1, 0, 1]}
        cache = {}

        def velocity(X):
            x, y, z = X.entries()
            g = x.max(-b(1)).min(b(1))
            return mat(
                3, 1, [b(18) / 7 * x - 9 * y - b(27) / 7 * g, y - x - z, beta * y]
            )

        def advance(X, level=0):
            step = h / (1 << level)
            V = velocity(X)
            err = 15 * norm(V) * step * step
            # First-order Taylor enclosure with global Lipschitz bound.
            Y = X + V * step
            xmin = X[0, 0].union(Y[0, 0]) + b(0, err)
            if xmin > 1:
                r = 1
            elif xmin < -1:
                r = -1
            elif xmin > -1 and xmin < 1:
                r = 0
            elif level < 9:
                return advance(advance(X, level + 1), level + 1)
            else:
                return Y + mat(3, 1, [b(0, err)] * 3)
            A, c = fields[r]
            if (r, level) not in cache:
                cache[r, level] = (-A * step).exp()
            return c + cache[r, level] * (X - c)

        for _ in range(rate * 8 // 5):
            out.append(shell(X, 15 * norm(velocity(X)) * h * h / 4))
            X = advance(X)
        out.extend([shell(X, b(0)), shell(tip, b(0))])
        assert all(
            200 * p[0] + 143 * p[1] + 106 * p[2] > U * (e + r) * D for p, e, r in out
        )
        return close(out)


def invert(edges):
    def neg(p):
        return tuple(-x for x in p)

    return [(neg(p), neg(q), r) for p, q, r in edges]


def separate(A, B, d, depth=0):
    """Disjointness of rational segments thickened by total L-infinity radius d."""
    p, q = A
    r, s = B
    if any(
        max(i, j) + d < min(k, l) or max(k, l) + d < min(i, j)
        for i, j, k, l in zip(p, q, r, s)
    ):
        return True
    if depth >= 12:
        return False

    def twice(v):
        return tuple(2 * x for x in v)

    def span(a, c):
        return max(abs(x - y) for x, y in zip(a, c))

    if span(r, s) > span(p, q):
        p, q, r, s = r, s, p, q
    mid = tuple(x + y for x, y in zip(p, q))
    W = (twice(r), twice(s))
    return separate((twice(p), mid), W, 2 * d, depth + 1) and separate(
        (mid, twice(q)), W, 2 * d, depth + 1
    )


def crossing(P, Q, A, B):
    """Oriented contribution for the chosen projection. Use the positive depth only."""
    a, b, c = P
    h, k, l = Q
    x, y, z = A
    u, v, w = B
    da, db, dc = h - a, k - b, l - c
    dx, dy, dz = u - x, v - y, w - z
    det = dx * db - dy * da
    if not det:
        if (x - a) * db == (y - b) * da:
            raise ValueError("collinear")
        return
    sign = 1 if det > 0 else -1
    det = abs(det)
    # P+t(Q-P)=A+s(B-A) in the projected plane.
    t = -sign * ((x - a) * dy - (y - b) * dx)
    s = -sign * ((x - a) * db - (y - b) * da)
    if not (0 <= t <= det and 0 <= s <= det):
        return
    if min(t, s, det - t, det - s) == 0:
        raise ValueError("incident")
    height = (c - z) * det + t * dc - s * dz
    assert height != 0
    if height > 0:
        return Fraction(t, det), sign


def link(C, L, view=0):
    """Degree of the Gauss map, retaining the ordered passages around both caps."""
    letters = []
    R = invert(L)

    def proj(p):
        x, y, z = p
        return 200 * x + 143 * y + 106 * z, y + view * z, z

    caps = []
    for g, edges in [("R", L), ("L", R)]:
        for a, b1, k in edges:
            A, B = proj(a), proj(b1)
            assert A[0] != B[0] or A[1] != B[1]
            caps.append(
                (
                    min(A[0], B[0]) - U * k,
                    max(A[0], B[0]) + U * k,
                    min(A[1], B[1]) - (1 + abs(view)) * k,
                    max(A[1], B[1]) + (1 + abs(view)) * k,
                    (a, b1),
                    k,
                    g,
                    A,
                    B,
                )
            )
    div = 20 * D
    buckets = {}
    for e in caps:
        for j in range(e[0] // div, e[1] // div + 1):
            buckets.setdefault(j, []).append(e)
    for p, q, d in C:
        P, Q = proj(p), proj(q)
        if P[:2] == Q[:2]:
            raise ValueError("collapsed")
        lo, hi = min(P[0], Q[0]) - U * d, max(P[0], Q[0]) + U * d
        low, high = (
            min(P[1], Q[1]) - (1 + abs(view)) * d,
            max(P[1], Q[1]) + (1 + abs(view)) * d,
        )
        hits = []
        for j in range(lo // div, hi // div + 1):
            for xmin, xmax, ymin, ymax, edge, k, g, A, B in buckets.get(j, ()):
                if xmax < lo or xmin > hi or ymax < low or ymin > high:
                    continue
                if j != max(lo, xmin) // div:
                    continue
                if not separate((p, q), edge, d + k):
                    raise ArithmeticError("refine")
                c = crossing(P, Q, A, B)
                if c:
                    t, sign = c
                    # Orient the left and right generators to count lobe turns positively.
                    if g == "R":
                        sign = -sign
                    hits.append((t, g if sign > 0 else g.lower()))
        letters.extend(y for _, y in sorted(hits))
    return reduce(letters)


def reduce(word):
    L = []
    for x in word:
        if L and L[-1] == x.swapcase():
            L.pop()
        else:
            L.append(x)
    while len(L) > 1 and L[0] == L[-1].swapcase():
        L = L[1:-1]
    return rotate("".join(L))


def rotate(w):
    return min((w[j:] + w[:j] for j in range(len(w))), default="")


def mirror(w):
    return rotate(w.translate(str.maketrans("LRlr", "RLrl")))


def prove(row, record):
    assert row["id"] == record["id"] and row["beta"] == record["beta"]
    ctx.dps = 190 if row["id"].startswith("K") else 110
    pieces, cert = cycle(row)
    assert cert["full_period_x_maxima"] == record["peaks"]
    assert cert["upward_returns"] == record["returns"]
    assert record["symmetric"] == (row["inv"] == -1)
    for k in (1, 2, 4, 8):
        C, outward = sample_orbit(pieces, row["inv"], 40 * k)
        assert outward and b(cert["full_period"]) < 64 * len(outward)
        if record["x"] != row["states"][0][0]:
            assert not record["symmetric"]
            C = invert(C)
            outward = mirror(outward)
        L = obstacle(b(row["beta"]), 100 * k)
        try:
            for v in [0, 1, -1, 2]:
                try:
                    word = link(C, L, v)
                    break
                except ValueError:
                    pass
            else:
                raise ArithmeticError("no regular projection")
        except ArithmeticError:
            if k == 8:
                raise
            continue
        if row["inv"] == -1:
            assert mirror(word) == word
        return {
            "id": row["id"],
            "word": word,
            "outward": outward,
            "J": len(outward),
            "orbit_edges": len(C),
            "obstacle_edges": len(L),
            "view": v,
        }


def worker(args):
    record, src = args
    name = record["id"]
    if record["source"] == "word":
        a, w = name.split("_")
        row = solve(w, a)
    elif record["source"] == "card":
        row = src
    else:
        row = expand(src)
    return prove(row, record)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--roots", type=Path, required=True, help="Output of seeds.py")
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--id", nargs="+")
    p.add_argument("--resume", action="store_true")
    a = p.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    data = json.loads((ROOT / "results/chua-design/index.json").read_text())
    roots = {r["id"]: r for r in json.loads(a.roots.read_text())}
    roots.update(
        {
            "K" + str(r["K"]): r
            for r in map(
                json.loads,
                (ROOT / "results/chua-peak-search/peaks.jsonl")
                .read_text()
                .splitlines(),
            )
        }
    )
    if a.id:
        assert set(a.id) <= {r["id"] for r in data}
    with ProcessPoolExecutor(a.jobs) as pool:
        future = {}
        for d in reversed(data):
            if a.id and d["id"] not in a.id:
                continue
            f = a.cache / (d["id"] + ".json")
            if a.resume and f.exists():
                continue
            future[pool.submit(worker, (d, roots.get(d["id"])))] = f
        errors = []
        for job in as_completed(future):
            file = future[job]
            try:
                result = job.result()
                file.write_text(json.dumps(result) + "\n")
                print(file.stem, result["word"], flush=True)
            except Exception as e:
                errors.append(file.stem)
                print(file.stem, type(e).__name__, repr(e), flush=True)
                if len(future) <= 12:
                    raise
        if errors:
            raise SystemExit("unresolved " + str(errors))


if __name__ == "__main__":
    main()
