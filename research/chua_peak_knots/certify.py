"""Replay oriented integer knot diagrams of the 106 remaining peak-search markers."""

import argparse
import gzip
import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import regina
from alexander import crossing_sign, evaluations
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
for module in ("chua_layer_atlas", "chua_word_prediction", "chua_separation"):
    sys.path.insert(0, str(ROOT / "research" / module))

from isotopy import certify_polygon
from knots import reference
from polygon import integer_pd
from words import cycle, expand

if not __debug__:
    raise RuntimeError("Enable assertions for the proofs")


def encode(obj):
    return json.dumps(obj, separators=(",", ":")).encode()


def digest(obj):
    return hashlib.sha256(encode(obj)).hexdigest()


def read_pd(knot):
    return [tuple(x - 1 for x in row) for row in knot.pdData()]


def signature(knot):
    """No reflection, orientation reversal, or diagram rotation."""
    return knot.sig(False, False, False)


def identity(key, code, pd):
    """Check the signature, including the two small named identifications."""
    knot = regina.Link.fromSig(code)
    assert knot.countComponents() == 1 and knot.isClassical()
    assert knot.size() == len(pd) and code == signature(knot)
    det, odd = evaluations(pd)
    assert key != "K75" or det == 475
    if key in ("K3", "K8"):
        regina.RandomEngine.reseedWithDefault()
        knot.simplify()
        if key == "K3":
            assert knot.countComponents() == 1 and knot.size() == 0
            name = "unknot"
        else:
            assert knot.sig(False, False) == reference(2, 5).sig(False, False)
            name = "T(2,5)"
    else:
        assert odd > 1
        name = "nontrivial"
    return {"determinant": det, "alexander_2_odd": str(odd), "knot": name}


def diagram(key, points, samples):
    """Extract the oriented diagram directly from the proved integer vertices."""
    view = 3
    pd = integer_pd(points, view)
    n = len(pd)
    assert n > 1
    knot = regina.Link.fromPD([[i + 1 for i in v] for v in pd])
    assert knot.countComponents() == 1 and knot.isClassical()
    # Check every signed crossing and all oriented edge labels under conversion.
    assert sorted(pd) == sorted(read_pd(knot))
    for i, row in enumerate(pd):
        assert knot.crossing(i).sign() == crossing_sign(row, n)
    code = signature(knot)
    return {
        "samples": samples,
        "vertices": len(points),
        "sha256": digest(points),
        "projection": view,
        "crossings": n,
        "pd_sha256": digest(pd),
        "signature": code,
        **identity(key, code, pd),
    }


def polygon(key, raw, design, samples):
    """Reconstruct the archived fixed parameter and verify its selected orbit."""
    row = expand(raw)
    ctx.dps = 190
    flights = []
    _, cert = cycle(row, flights)
    assert row["id"] == key == design["id"]
    assert row["beta"] == design["beta"]
    assert (row["inv"] == -1) == design["symmetric"]
    assert cert["status"] == "passed"
    assert cert["full_period_x_maxima"] == design["peaks"] == raw["K"]
    assert cert["upward_returns"] == design["returns"]
    for field, value in zip("xyz", (row["states"][0][0], *raw["yz"]), strict=True):
        assert Fraction(value) == Fraction(design[field])
    points, proof = certify_polygon(
        row, samples=samples, witness=flights, physical_cones=True
    )
    assert proof["status"] == "certified" and proof["sha256"] == digest(points)
    return points


def verify(job):
    key, raw, design, entry, diagrams_only, cache = job
    if diagrams_only:
        code = entry["signature"]
        pd = read_pd(regina.Link.fromSig(code))
        assert len(pd) == entry["crossings"]
        for field, value in identity(key, code, pd).items():
            assert entry[field] == value, (key, field)
    else:
        n = entry["samples"]
        points = polygon(key, raw, design, n)
        assert diagram(key, points, n) == entry, key
        if cache:
            (cache / (key + ".json.gz")).write_bytes(gzip.compress(encode(points), 1))
    return key, entry["crossings"], entry["knot"]


def read(name):
    return json.loads((RESULTS / name).read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--id", nargs="+", help="e.g. K3 K75")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--cache", type=Path, help="Export verified gzipped integer polygons"
    )
    parser.add_argument(
        "--diagrams-only",
        action="store_true",
        help="Start at the saved signatures and skip the ODE and projection",
    )
    args = parser.parse_args()
    if args.cache:
        if args.diagrams_only:
            parser.error("--cache requires the full verification")
        args.cache.mkdir(exist_ok=True, parents=True)
    records = read("chua-peak-knots/diagrams.json")
    named = read("chua-extended-knots/peaks.json")
    design = {
        r["id"]: r for r in read("chua-design/index.json") if r["source"] == "peak"
    }
    with (RESULTS / "chua-peak-search/peaks.jsonl").open() as stream:
        roots = {"K" + str(r["K"]): r for r in map(json.loads, stream)}
    assert len(records) == 106 and len(named) == 9
    assert (
        len(roots) == 115
        and roots.keys() == design.keys() == records.keys() | named.keys()
    )
    assert len({r["alexander_2_odd"] for r in records.values()}) == len(records)
    jobs = [
        (key, roots[key], design[key], records[key], args.diagrams_only, args.cache)
        for key in args.id or records
    ]
    with ProcessPoolExecutor(args.jobs) as pool:
        for record in pool.map(verify, jobs):
            print(*record, flush=True)


if __name__ == "__main__":
    main()
