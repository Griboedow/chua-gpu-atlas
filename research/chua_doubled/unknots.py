"""Verify the unknot type by simplifying certified parent diagrams."""

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_extended_knots"))
from extend import integer_diagram, records, regina, to_regina
from punctures import one


def verify(roots, full):
    cards = {r["id"]: r for r in json.loads(roots.read_text())}
    boxes = records("chua-robust/boxes.json") | records("chua-robust/more.json")
    archive = records("chua-extended-knots/jones.json")
    words = records("chua-separation/words.json")
    links = records("chua-doubled/adjacency.json") + records(
        "chua-doubled/intermediate-links.json"
    )
    parents = {r["parent"] for r in links}
    # Each CR parent inherits the knot of the base at the symmetry-breaking
    # endpoint. Its own diagram is outside the earlier polygon archive.
    inherited = {name for name in parents if name.endswith("_CR")}
    assert len(parents) == 24 and inherited == {"E05_CR", "S08_CR", "S11_CR"}
    result = {}
    for key in sorted(parents - inherited):
        raw, entry = one(
            key, cards.get(key), boxes[key], archive[key], words[key], full
        )
        # A mirror is an unknot exactly when the original is. Read the
        # pre-inversion polygon whose digest was verified by one().
        view = 1 if key == "E05_CRLL" else 3
        diagram = to_regina(integer_diagram(json.loads(raw), view))
        assert diagram.isClassical() and diagram.countComponents() == 1
        initial = diagram.size()
        regina.RandomEngine.reseedWithDefault()
        diagram.simplify()
        assert diagram.countComponents() == 1 and diagram.size() == 0
        result[key] = {
            "sha256": entry["sha256"],
            "projection": view,
            "crossings": initial,
            "reduced_crossings": diagram.size(),
            "knot": "unknot",
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roots", type=Path, required=True, help="Output of seeds.py")
    parser.add_argument(
        "--full", action="store_true", help="Repeat the polygon isotopies"
    )
    args = parser.parse_args()
    print(json.dumps(verify(args.roots, args.full), indent=2))
