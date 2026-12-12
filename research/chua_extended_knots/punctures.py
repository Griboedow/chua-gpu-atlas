"""Verify Jones polynomials and isotopies off both outer vertical lines."""

import argparse
import hashlib
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

from extend import ROOT, SCALE, polynomial, records, subdivide, vertices
from flint import arb as b
from flint import ctx

sys.path.insert(0, str(ROOT / "research/chua_separation"))
from isotopy import prepare, prove, unpack_witness
from robust import proof, setup
from summary import classes, include_aliases
from words import cycle, expand, mirror, propagate, rotate, solve

from validate import normalized

PEAKS = {"K4", "K5", "K6", "K7", "K10", "K11", "K13", "K15", "K30"}
TICKS = 1 << 30


def outward(points, sign):
    """Read the exact outward crossings of the signed integer polygon."""
    hits = []
    for (x, y, _), (X, Y, _) in zip(points, points[1:] + points[:1]):
        for side, letter in ((-1, "L"), (1, "R")):
            a = 2 * side * sign * x - 3 * SCALE
            c = 2 * side * sign * X - 3 * SCALE
            assert a != 0, "vertex on cut level"
            if a * c < 0:
                ordinate = side * sign * (abs(c) * y + abs(a) * Y)
                assert ordinate != 0, "edge hits puncture"
                assert (a < c) == (ordinate > 0), "reversed passage"
                if ordinate > 0:
                    hits.append(letter)
    return rotate("".join(hits))


def endpoints(pts, lo, hi):
    """Vertices bounding a polygonal subarc in units of TICKS per edge."""
    i, r = divmod(lo, TICKS)
    j, s = divmod(hi, TICKS)
    if r == s == 0:
        return pts[i : j + 1]
    # Subdivisions are dyadic, starting with a power of two edges.
    assert hi <= (i + 1) * TICKS
    return [
        tuple(
            b(x) + b(u - i * TICKS) * (y - x) / TICKS
            for x, y in zip(pts[i], pts[i + 1])
        )
        for u in (lo, hi)
    ]


def separates(side, actual, poly):
    """Both the orbit and polygon fit in the same open half-space."""
    x = actual[0, 0] - b(3) * side / 2
    y = actual[1, 0]
    return (
        (x > 0 and all(2 * p[0] > 3 * side * SCALE for p in poly))
        or (x < 0 and all(2 * p[0] < 3 * side * SCALE for p in poly))
        or (y > 0 and all(p[1] > 0 for p in poly))
        or (y < 0 and all(p[1] < 0 for p in poly))
    )


def avoids(points, arcs, n, inv):
    """Check every phase of the straight-line deformation to the polygon."""
    assert n > 0 and (n & (n - 1)) == 0
    assert len(points) == len(arcs) * n * (2 if inv == -1 else 1)
    if inv == -1:
        half = len(points) // 2
        assert points[half:] == [tuple(-v for v in x) for x in points[:half]]
    checked = 0
    for i, (side, A, c, X, t) in enumerate(arcs):
        pts = points[i * n : (i + 1) * n] + [points[(i + 1) * n % len(points)]]
        if side == 0:
            # The validated orbit has |x| <= 1 on this flight.
            assert all(2 * abs(p[0]) < 3 * SCALE for p in pts)
            continue
        # The validated orbit has side*x >= 1. This excludes the opposite line.
        assert all(side * p[0] > 0 for p in pts)
        size = n * TICKS
        targets = [(0, size)]
        while targets:
            lo, hi = targets.pop()
            checked += 1
            if 4 * (hi - lo) * t < size:
                dt = t * b(lo).union(b(hi)) / size
                actual = propagate(A, X, dt) + c
                if separates(side, actual, endpoints(pts, lo, hi)):
                    continue
            assert hi - lo > 1, "unresolved line avoidance"
            mid = (lo + hi) // 2
            targets.extend([(lo, mid), (mid, hi)])
    return checked


def same_branch(row, ref):
    """Put the decimal orbit in the same uniqueness box as the marker."""
    witness = []
    ctx.dps = 110
    _, cert = cycle(row, witness)
    assert cert["status"] == "passed"
    assert (
        cert["upward_returns"] == ref["returns"]
        and cert["full_period_x_maxima"] == ref["peaks"]
    )
    anchor = {"beta": row["beta"], "peaks": ref["peaks"], "returns": ref["returns"]}
    result = proof(setup(row), (anchor, witness), ref["beta_radius"], False)
    assert result == ref["beta_only"]


def one(key, row, ref, trial, word, full=False):
    """Generate the polygon before inversion and its signed polynomial."""
    if row is None:
        chart, code = key.split("_")
        row = solve(code, chart)
    is_peak = key in PEAKS
    refined, n = trial["refined"], trial["samples"]
    witness = []
    if is_peak:
        assert not refined
        # expand converts the two section decimals to Arb enclosures.
        initial_yz = row["yz"]
        row = expand(row)
        ctx.dps = 190
        _, cert = cycle(row, witness)
        assert cert["status"] == "passed"
        assert cert["full_period_x_maxima"] == ref["peaks"]
        assert cert["upward_returns"] == ref["returns"]
        sign = 1
    else:
        initial_yz = row["states"][0][1:]
        marker = normalized(row, witness=witness)
        assert marker["peaks"] == ref["peaks"] and marker["returns"] == ref["returns"]
        sign = ref["sign"]
        same_branch(row, ref)
        if full:
            assert (
                proof(setup(row), (marker, witness), ref["beta_radius"], False)
                == ref["beta_only"]
            )
    assert row["id"] == key and row["beta"] == ref["beta"]
    assert (row["inv"] == -1) == ref["symmetric"]
    for k, x in zip("xyz", (row["states"][0][0], *initial_yz), strict=True):
        assert sign * Fraction(x) == Fraction(ref[k])
    with ctx.workdps(125):
        arcs = unpack_witness(row, witness)
        if refined:
            arcs = subdivide(arcs)
        if is_peak or full:
            points, cells = prepare(arcs, row["inv"], n)
            prove(cells, arcs, physical_cones=True)
        else:
            points = vertices(arcs, row["inv"], n)
        raw = json.dumps(points, separators=(",", ":"))
        digest = hashlib.sha256(raw.encode()).hexdigest()
        if not is_peak:
            assert digest == ref["polygon_sha256"]
        checked = avoids(points, arcs, n, row["inv"])
    assert outward(points, sign) == word["outward"] == word["word"]
    coeff, view = polynomial(points, sign)
    entry = {
        "sign": sign,
        "samples": n,
        "refined": refined,
        "checks": checked,
        "sha256": digest,
        "projection": view,
        "coefficients": coeff,
    }
    assert entry == trial, (key, entry)
    return raw, entry


def summarize(verified, design):
    old = records("chua-separation/words.json")
    assert sum(bool(row["coefficients"]) for row in old.values()) == 75
    for key, entry in verified.items():
        row = old[key]
        if row["coefficients"]:
            assert row["coefficients"] == entry["coefficients"]
        row["coefficients"] = entry["coefficients"]
    include_aliases(old)
    assert (
        len(old) == 538
        and sum(bool(row["coefficients"]) for row in old.values()) == 432
    )

    # A missing polynomial can only improve the count in a shared class
    # or by distinguishing a nonsymmetric orbit from its own inverse.
    def word_class(row):
        w = row["word"]
        return min(w, mirror(w)), row["symmetric"]

    multiplicity = Counter(map(word_class, old.values()))
    for row in old.values():
        if not row["coefficients"]:
            assert multiplicity[word_class(row)] == 1
            assert row["symmetric"] or row["word"] != mirror(row["word"])
    distinct = {tuple(map(tuple, r["coefficients"])) for r in verified.values()}
    assert len(distinct) == 14
    print(len(distinct), "distinct coefficient lists")
    for src, expected in (
        ("card", (32, 28)),
        ("word", (111, 86)),
        ("peak", (190, 115)),
        (None, (304, 204)),
    ):
        rows = [old[r["id"]] for r in design if src is None or r["source"] == src]
        counts = tuple(classes(rows, q)["jones"] for q in (False, True))
        assert counts == expected
        print(src or "all", *counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roots", type=Path, help="Output of seeds.py")
    parser.add_argument(
        "--summary", action="store_true", help="Only check the archived counts"
    )
    parser.add_argument(
        "--cache", type=Path, help="Export integer vertices and metadata"
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--id", nargs="+")
    parser.add_argument(
        "--full",
        action="store_true",
        help="Repeat marker isotopy and marker inclusion in the beta box",
    )
    args = parser.parse_args()
    design = records("chua-design/index.json")
    archive = records("chua-extended-knots/jones.json")
    refs = records("chua-robust/boxes.json") | records("chua-robust/more.json")
    for key, ref in refs.items():
        assert archive[key]["sha256"] == ref["polygon_sha256"]
        assert archive[key]["sign"] == ref["sign"]
    refs.update({r["id"]: r for r in design if r["id"] in PEAKS})
    assert archive.keys() == refs.keys() and len(archive) == 432
    if args.summary:
        summarize(archive, design)
        return
    if not args.roots:
        parser.error("--roots is required for verification")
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
    words = records("chua-separation/words.json")
    if args.cache:
        args.cache.mkdir(exist_ok=True, parents=True)
    verified = {}
    with ProcessPoolExecutor(args.jobs) as pool:
        future = {
            pool.submit(
                one, key, roots.get(key), refs[key], archive[key], words[key], args.full
            ): key
            for key in args.id or refs
        }
        for job in as_completed(future):
            key = future[job]
            raw, entry = job.result()
            verified[key] = entry
            print(key, entry["samples"], entry["checks"], flush=True)
            if args.cache:
                (args.cache / (key + ".json")).write_text(raw)
                meta = {
                    k: v
                    for k, v in entry.items()
                    if k not in ("coefficients", "projection")
                }
                (args.cache / (key + ".meta")).write_text(json.dumps(meta) + "\n")
    if not args.id:
        summarize(verified, design)


if __name__ == "__main__":
    main()
