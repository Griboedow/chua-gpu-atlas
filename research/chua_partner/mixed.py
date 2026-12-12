"""Marked mixed crossings of one primitive Chua sink and its inverse partner."""

import argparse
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_separation"))
from words import b, ctx, cycle, expand, solve

# isort: split
from isotopy import SCALE, U, delta, excludes, hull, iv, prepare, synchronous

if not __debug__:
    raise RuntimeError("Enable assertions for the orbit certificates")

CUT = 3 * SCALE // 2


def representative(i, j, w):
    n = len(w)
    for _ in range(n):
        if w[i - 1] == w[j - 1]:
            return (i, j)
        i, j = (i - 1) % n, (j - 1) % n
    return (0, (j - i) % n)


def labels(word):
    swap = word.translate(str.maketrans("LR", "RL"))
    return [min(word[k:] + word[:k], swap[k:] + swap[:k]) for k in range(len(word))]


def normalize(word, events):
    """Minimize each signed sparse table over admissible marked phase choices."""
    n = len(word)
    choices = labels(word)
    least = min(choices)
    roots = [k for k, label in enumerate(choices) if label == least]
    reduced = [Counter(), Counter()]
    for (depth, i, j), c in events.items():
        if c:
            reduced[depth][representative(i % n, j % n, word)] += c

    def table(row, k):
        W = word[k:] + word[:k]
        return sorted(
            [*representative((i - k) % n, (j - k) % n, W), c]
            for (i, j), c in row.items()
            if c
        )

    return [min(table(row, k) for k in roots) for row in reduced]


def marks(vertices, cells):
    word = []
    indices = []
    for k, c in enumerate(cells):
        p, q = vertices[k], vertices[(k + 1) % len(vertices)]
        mark = None
        for sign in (-1, 1):
            level = sign * b(3) / 2
            if c.box[0].contains(level):
                # If the box meets a marking ray the segment and its
                # homotopy either miss it or cross it strictly outward.
                if sign * c.box[1] < 0:
                    continue
                if not (sign * c.box[1] > 0 and sign * c.velocity[0] > 0):
                    raise ArithmeticError("cut velocity")
                if c.start[0].contains(level) or c.end[0].contains(level):
                    raise ArithmeticError("endpoint on cut")
                if sign * p[0] < CUT < sign * q[0]:
                    assert mark is None
                    mark = sign
        indices.append((len(word), mark))
        if mark:
            word.append("R" if mark == 1 else "L")
    assert word
    return "".join(word), indices


def mirror(C):
    def neg(v):
        return tuple(-x for x in v)

    return type(C)(
        -C.r,
        C.h,
        neg(C.start),
        neg(C.end),
        neg(C.box),
        neg(C.velocity),
        neg(C.base_velocity),
    )


def span(v):
    return int((v * SCALE).lower().floor().unique_fmpz()), int(
        (v * SCALE).upper().ceil().unique_fmpz()
    )


def disjoint(a, c, mats, cache):
    for physical in (False, True):
        if physical:
            w = hull([x / a.h for x in a.velocity], [x / c.h for x in c.velocity])
            scale = (a.h + c.h) * U
        else:
            w = hull(a.velocity, c.velocity)
            scale = b(1, 1)
        if excludes(delta(a.end, c.start), w, scale) or excludes(
            delta(c.end, a.start), w, scale
        ):
            return True
    if a.r == c.r:
        A = mats[a.r]
        if id(a.h) not in cache:
            cache[id(a.h)] = iv.propagate(A, iv.identity(3), U * a.h)
        return synchronous(a, c, A, cache[id(a.h)])
    return False


def offset(entry, xn, den):
    n, sign = entry
    if sign is None:
        return n
    assert sign * xn != CUT * den
    return n + int(sign * xn > CUT * den)


def crossing(vertices, i, j, marks, events):
    p, q = vertices[i], vertices[(i + 1) % len(vertices)]
    r, s = vertices[j], vertices[(j + 1) % len(vertices)]
    x, y, z = p
    h, k, l = q
    a, b0, c = r
    u, v, w = s
    # Second segment is from -r to -s.
    dx, dy, dz = h - x, k - y, l - z
    ex, ey, ez = a - u, b0 - v, c - w
    det = dx * ey - dy * ex
    rx, ry = -a - x, -b0 - y
    t = rx * ey - ry * ex
    f = rx * dy - ry * dx
    if not det:
        if not (t or f):
            raise ArithmeticError("collinear")
        return
    sign = 1 if det > 0 else -1
    den = abs(det)
    t *= sign
    f *= sign
    if not (0 <= t <= den and 0 <= f <= den):
        return
    if min(t, f, den - t, den - f) == 0:
        raise ArithmeticError("vertex")
    height = (z + c) * den + dz * t - ez * f
    assert height
    xn = x * den + dx * t
    m = offset(marks[i], xn, den)
    n = offset(marks[j], -xn, den)
    # The antipodal crossing at the swapped pair has opposite determinant.
    events[height < 0, m, n] += sign
    events[height < 0, n, m] -= sign


def certificate(pieces, samples):
    vertices, cells = prepare(pieces, 1, samples)
    word, indices = marks(vertices, cells)
    mats = {r: A for r, A, _, _, _ in pieces}
    cache = {}
    neg = [mirror(c) for c in cells]
    boxes = []
    for i, c in enumerate(cells):
        (lo, hi), (bot, top), (a, d) = map(span, c.box)
        boxes.append((lo, hi, bot, top, a, d, i, False))
        boxes.append((-hi, -lo, -top, -bot, -d, -a, i, True))
    active = [[], []]
    events = Counter()
    for lo, hi, b0, b1, c0, c1, i, second in sorted(boxes):
        active[not second] = [s for s in active[not second] if s[0] >= lo]
        for _, B0, B1, C0, C1, j in active[not second]:
            if j < i or b1 < B0 or B1 < b0:
                continue
            if not (c1 < C0 or C1 < c0) and not disjoint(cells[i], neg[j], mats, cache):
                raise ArithmeticError(f"collision {i}/{j}")
            crossing(vertices, i, j, indices, events)
        active[second].append((hi, b0, b1, c0, c1, i))
    return word, normalize(word, events)


def align(pieces):
    """Match the terminal-time grids of the long outer visits."""
    out = []
    for r, A, c, X, t in pieces:
        duration = 6 if t > 6 else 3
        if r and t > duration:
            prefix = t - duration
            out.append((r, A, c, X, prefix))
            out.append((r, A, c, (A * prefix).exp() * X, b(duration)))
        else:
            out.append((r, A, c, X, t))
    return out


def one(record, row, word, mesh=None):
    name = record["id"]
    peak_yz = None
    if record["source"] == "word":
        family, code = name.split("_")
        row = solve(code, family)
    elif record["source"] != "card":
        peak_yz = row["yz"]
        row = expand(row)
    assert row["id"] == name and row["beta"] == record["beta"] and row["inv"] == 1
    x, y, z = row["states"][0]
    sign = Fraction(record["x"]) / Fraction(x)
    assert sign in (1, -1) and not record["symmetric"]
    point = (x, y, z) if peak_yz is None else (x, *peak_yz)
    for key, value in zip("xyz", point, strict=True):
        assert Fraction(record[key]) == sign * Fraction(str(value))
    ctx.dps = 190 if name.startswith("K") else 110
    pieces, cert = cycle(row)
    assert (
        cert["status"] == "passed"
        and cert["full_period_x_maxima"] == record["peaks"]
        and cert["upward_returns"] == record["returns"]
    )
    if mesh is None:
        grids = [(False, n) for n in (48, 96, 192, 384, 768, 1536)]
        grids.extend((True, n) for n in (192, 384, 768, 1536))
    else:
        n, match = mesh["samples"], mesh.get("aligned", False)
        assert type(n) is int and n >= 4 and type(match) is bool
        grids = [(match, n)]
    with ctx.workdps(55):
        for matched, samples in grids:
            try:
                w, signs = certificate(align(pieces) if matched else pieces, samples)
                break
            except ArithmeticError:
                if (matched, samples) == grids[-1]:
                    raise
    if sign < 0:
        w = w.translate(str.maketrans("LR", "RL"))
        signs = signs[::-1]
    assert word == min(w[k:] + w[:k] for k in range(len(w)))
    item = {"signs": signs, "samples": samples}
    if matched:
        item["aligned"] = True
    return item


def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--roots", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--id", nargs="+")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--resume", action="store_true")
    p.add_argument(
        "--replay",
        action="store_true",
        help="Verify all requested rows using the published meshes",
    )
    args = p.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    data = json.loads((ROOT / "results/chua-design/index.json").read_text())
    words = json.loads((ROOT / "results/chua-separation/words.json").read_text())
    roots = {r["id"]: r for r in json.loads(args.roots.read_text())}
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
    keys = {k: min(labels(x["word"])) for k, x in words.items() if not x["symmetric"]}
    repeated = Counter(keys.values())
    records = [
        r
        for r in data
        if not r["symmetric"]
        and (
            r["id"] in args.id
            if args.id
            else not r["id"].startswith("K") or repeated[keys[r["id"]]] > 1
        )
    ]
    if args.id and set(args.id) != {r["id"] for r in records}:
        p.error("select known asymmetric records")
    target = ROOT / "results/chua-partner/partner.json"
    archived = json.loads(target.read_text()) if args.replay else {}
    if args.resume and args.replay:
        p.error("a full replay cannot reuse cached results")
    if args.replay and not args.id:
        assert set(archived) == {r["id"] for r in records}
    with ProcessPoolExecutor(args.jobs) as pool:
        todo = {}
        for record in records:
            name = record["id"]
            outfile = args.cache / (name + ".json")
            if args.resume and outfile.exists():
                continue
            todo[
                pool.submit(
                    one,
                    record,
                    roots.get(name),
                    words[name]["word"],
                    archived[name] if args.replay else None,
                )
            ] = outfile
        failures = []
        for job in as_completed(todo):
            file = todo[job]
            try:
                result = job.result()
                if args.replay:
                    assert result == archived[file.stem]
                file.write_text(json.dumps(result) + "\n")
                print(file.stem, result["samples"], len(result["signs"][0]), flush=True)
            except Exception as e:
                print(file.stem, type(e).__name__, repr(e), flush=True)
                failures.append(file.stem)
                if len(records) < 10:
                    raise
        if failures:
            raise SystemExit("unresolved records: " + ", ".join(failures))


if __name__ == "__main__":
    run()
