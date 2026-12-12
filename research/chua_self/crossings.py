"""Alexander color equations on translated lifts of a periodic orbit."""

import argparse
import hashlib
import heapq
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results"
P = 1_000_003
LEVEL = 15 * 10**25


def records(path):
    return json.loads((RESULTS / path).read_text())


def events(xyz, level=LEVEL):
    """Read marks and ordinary crossings from an integer xy diagram."""
    seq = []
    edges = []
    n = len(xyz)
    for i, (x, y, z) in enumerate(xyz):
        X, Y, Z = xyz[(i + 1) % n]
        dx, dy, dz = X - x, Y - y, Z - z
        if abs(x) == level or dx == dy == 0:
            raise ValueError("degenerate projection")
        px, py, _ = xyz[i - 1]
        if dx * (py - y) == dy * (px - x) and dx * (px - x) + dy * (py - y) > 0:
            raise ValueError("projected backtracking")
        for r in (-1, 1):
            if (r * x < level) != (r * X < level):
                a = level - r * x
                h = r * dx
                if y * h + a * dy == 0:
                    raise ValueError("puncture")
                if (y * h + a * dy) * dx > 0:
                    if h < 0:
                        raise ValueError("inward event on outward ray")
                    seq.append((i, Fraction(a, h), "R" if r == 1 else "L", 0))
        edges.append((min(x, X), max(x, X), min(y, Y), max(y, Y), i, dx, dy, dz))
    active = []
    cid = 0
    for edge in sorted(edges):
        lo, _, bot, top, i, dx, dy, dz = edge
        x, y, z = xyz[i]
        active = [e for e in active if e[1] >= lo]
        for _, _, b, t, j, ux, uy, uz in active:
            if b > top or t < bot or abs(i - j) in (1, n - 1):
                continue
            X, Y, Z = xyz[j]
            rx, ry = X - x, Y - y
            det = dx * uy - dy * ux
            s = rx * uy - ry * ux
            r = rx * dy - ry * dx
            if det == 0:
                if s == 0:
                    raise ValueError("collinear projection")
                continue
            sign = 1 if det > 0 else -1
            den = abs(det)
            s *= sign
            r *= sign
            if not (0 <= s <= den and 0 <= r <= den):
                continue
            if s in (0, den) or r in (0, den):
                raise ValueError("vertex crossing")
            depth = (z - Z) * den + s * dz - r * uz
            if not depth:
                raise ValueError("spatial intersection")
            u, v = (i, Fraction(s, den)), (j, Fraction(r, den))
            if depth < 0:
                u, v = v, u
                sign *= -1
            seq += [(*u, "o", cid), (*v, sign, cid)]
            cid += 1
        active.append(edge)
    seq.sort(key=lambda e: e[:2])
    if any(a[:2] == b[:2] for a, b in itertools.pairwise(seq)):
        raise ValueError("coincident events")
    return [s[2:] for s in seq]


def lift(es, gaps):
    """Match the two passes only on the same sheet of the cyclic cover."""
    n = sum(k in ["L", "R"] for k, i in es)
    sheet = 0
    slots = {}
    for k, i in es:
        if k in ["L", "R"]:
            sheet += 1
        elif k == "o":
            slots[i] = sheet
    rows = []
    for a in gaps:
        layer = 0
        row = []
        for k, i in es:
            if k in ["L", "R"]:
                row.append((k, None))
                layer += 1
            elif k != "o":
                other = (a + layer - slots[i]) % n
                if other in gaps:
                    row.append((k, (i, other)))
            else:
                row.append((k, (i, a)))
        rows.append(row)
    return rows


def sparse(rows):
    """Eliminate short rows first. The column permutation gives the sign."""
    n = len(rows)
    cols = [set() for i in rows]
    for i, row in enumerate(rows):
        for j in row:
            cols[j].add(i)
    order = [(len(v), i) for i, v in enumerate(rows)]
    heapq.heapify(order)
    det = 1
    pivots = [None] * n
    while order:
        l, i = heapq.heappop(order)
        row = rows[i]
        if row is None or len(row) != l:
            continue
        if not l:
            return 0
        j = min(row, key=lambda t: len(cols[t]))
        pivots[i] = j
        det = det * row[j] % P
        r = pow(row[j], -1, P)
        for k in row:
            cols[k].remove(i)
        del row[j]
        for u in cols[j]:
            v = rows[u]
            m = v.pop(j) * r % P
            for k, c in row.items():
                q = (v.get(k, 0) - m * c) % P
                if q:
                    if k not in v:
                        cols[k].add(u)
                    v[k] = q
                elif k in v:
                    del v[k]
                    cols[k].remove(u)
            heapq.heappush(order, (len(v), u))
        rows[i] = None
    for i in range(n):
        while pivots[i] != i:
            j = pivots[i]
            pivots[i], pivots[j] = pivots[j], j
            det = -det
    return det % P


def equations(rows, vs, R, L):
    """One variable immediately after every underpass or cut."""
    over = {}
    act = []
    for row in rows:
        last = len(act) + sum(k != "o" for k, i in row) - 1
        for k, i in row:
            if k == "o":
                over[i] = last
            else:
                act.append((last, k, i))
                last = len(act) - 1
    A = []
    for j, (prev, k, i) in enumerate(act):
        row = {j: 1}
        if k in ("R", "L"):
            m = R if k == "R" else L
        else:
            t = vs[i[1]]
            m = t if k == 1 else pow(t, -1, P)
            a = over[i]
            row[a] = (row.get(a, 0) + m - 1) % P
        row[prev] = (row.get(prev, 0) - m) % P
        A.append({k: c for k, c in row.items() if c})
    return A


def signature(es, word):
    """Choose one deck orbit by the primitive period of the voltage word."""
    n = len(word)
    actual = "".join(k for k, _ in es if k in ("L", "R"))
    if n == 0 or len(actual) != n or actual not in word * 2:
        raise ValueError("wrong cyclic word")
    d = (word * 2).find(word, 1)
    offsets = range(0, n, d if d < n else 1)
    vs = {v: 2 + j * 9 for j, v in enumerate(offsets)}
    if max(vs.values()) >= P:
        raise ValueError("choose a larger field or recycle nonzero weights")
    rows = lift(es, offsets)
    a, b = [sparse(equations(rows, vs, R, L)) for R, L in [(2, 3), (5, 10)]]
    if b == 0:
        return "infinity" if a else "zero vector"
    return a * pow(b, -1, P) % P


def calculate(cache):
    words = records("chua-separation/words.json")
    knots = records("chua-extended-knots/jones.json")
    counts = Counter(r["word"] for r in words.values() if r["symmetric"])
    values = {}
    for name, r in words.items():
        w = r["word"]
        if not r["symmetric"] or counts[w] < 2:
            continue
        source = knots[name]
        raw = (cache / (name + ".json")).read_bytes()
        if hashlib.sha256(raw).hexdigest() != source["sha256"]:
            raise ValueError(name)
        points = json.loads(raw)
        if source["sign"] == -1:
            points = [tuple(-v for v in x) for x in points]
        values[name] = signature(events(points), w)
    return values


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "cache",
        type=Path,
        help="polygon directory from chua_extended_knots/punctures.py",
    )
    args = parser.parse_args()
    print(json.dumps(calculate(args.cache), sort_keys=True, indent=2))
