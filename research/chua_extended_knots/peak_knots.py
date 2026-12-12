"""Verify knot diagrams of the nine peak orbits with archived polygons."""

import json

from extend import RESULTS, integer_diagram, records, regina, to_regina
from knots import reference
from punctures import PEAKS, one

# These are candidate diagrams. Equality is checked after simplification.
SUMS = {"K11": 5, "K13": 7, "K15": 7}


def identify(key, points):
    diagram = to_regina(integer_diagram(points, 3))
    assert diagram.isClassical() and diagram.countComponents() == 1
    initial = diagram.size()
    regina.RandomEngine.reseedWithDefault()
    diagram.simplify()
    assert diagram.countComponents() == 1
    signature = diagram.sig(False, False)
    if key in SUMS:
        q = SUMS[key]
        target = reference(2, -q)
        target.composeWith(reference(2, q))
        assert (
            target.countComponents() == 1 and target.size() == diagram.size() == 2 * q
        )
        assert signature == target.sig(False, False)
        knot = f"T(2,-{q}) # T(2,{q})"
    else:
        assert diagram.size() == 0
        knot = "unknot"
    return {
        "knot": knot,
        "projection": 3,
        "crossings": initial,
        "reduced_crossings": diagram.size(),
        "signature": signature,
    }


def verify():
    archive = records("chua-extended-knots/jones.json")
    words = records("chua-separation/words.json")
    design = {row["id"]: row for row in records("chua-design/index.json")}
    results = {}
    with (RESULTS / "chua-peak-search/peaks.jsonl").open() as stream:
        for row in map(json.loads, stream):
            key = "K" + str(row["K"])
            if key not in PEAKS:
                continue
            assert key not in results and archive[key]["sign"] == 1
            raw, cert = one(key, row, design[key], archive[key], words[key], full=True)
            results[key] = dict(identify(key, json.loads(raw)), sha256=cert["sha256"])
    assert results.keys() == PEAKS
    return results


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
