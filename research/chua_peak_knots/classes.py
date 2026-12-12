"""Group all 538 chosen design markers by ambient knot type, with or without mirrors."""

import json
import re
from collections import defaultdict
from math import gcd
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results"


def read(name):
    return json.loads((RESULTS / name).read_text())


def odd_part(name):
    """Odd part of |Delta(2)| for the named torus knots and connected sums."""
    if name == "unknot":
        return "1"
    value = 1
    for term in name.split(" # "):
        match = re.fullmatch(r"T\((\d+),-?(\d+)\)", term)
        assert match, name
        p, q = map(int, match.groups())
        assert 1 < p < q and gcd(p, q) == 1
        factor, rest = divmod(2 ** (p * q) - 1, (2**p - 1) * (2**q - 1))
        assert not rest and factor % 2 == 1
        value *= factor
    return str(value)


def expansion(terms):
    """Coefficients of h^2 and h^3 when the polynomial variable is exp(h/2)."""
    second, r = divmod(sum(n * i**2 for i, n in terms), 8)
    third, s = divmod(sum(n * i**3 for i, n in terms), 48)
    assert r == s == 0
    return second, third


def classes():
    design = {r["id"]: r for r in read("chua-design/index.json")}
    cards_words = read("chua-extended-knots/diagrams.json")
    peaks = read("chua-extended-knots/peaks.json")
    diagrams = read("chua-peak-knots/diagrams.json")
    low = read("chua-peak-knots/jones3.json")
    assert low.keys() == diagrams.keys()
    jones = read("chua-extended-knots/jones.json")
    assert len(cards_words) == 423 and len(peaks) == 9 and len(diagrams) == 106
    named = cards_words | peaks
    assert len(design) == 538 and design.keys() == named.keys() | diagrams.keys()
    assert len(named) == 432 and named.keys() == jones.keys()
    assert len({r["alexander_2_odd"] for r in diagrams.values()}) == 106
    assert {k for k, r in diagrams.items() if r["knot"] != "nontrivial"} == {"K3", "K8"}

    # Same names have a proof by explicit diagram identification. Distinct
    # names here have different Jones polynomials, including the mirror pairs.
    by_name = {}
    for key, row in named.items():
        name = row["knot"]
        assert name == design[key]["knot"]
        coeff = tuple(map(tuple, jones[key]["coefficients"]))
        assert coeff and by_name.setdefault(name, coeff) == coeff
    assert len(by_name) == len(set(by_name.values())) == 14
    by_value = defaultdict(set)
    for name in by_name:
        by_value[odd_part(name)].add(name)
    shared = {v: names for v, names in by_value.items() if len(names) > 1}
    assert shared == {"3": {"T(2,3)", "T(2,-3)"}, "11": {"T(2,5)", "T(2,-5)"}}

    groups = defaultdict(list)
    values = {}
    cubic = {}
    for key in design:
        if key in named:
            label = named[key]["knot"]
            value = odd_part(label)
            _, third = expansion(by_name[label])
        else:
            label = diagrams[key]["knot"]
            value = diagrams[key]["alexander_2_odd"]
            third = low[key]["jones_3"]
            if label == "nontrivial":
                assert value not in by_value
                label = key
            else:
                assert value == odd_part(label) and label in by_name
                assert expansion(by_name[label]) == (low[key]["jones_2"], third)
        groups[label].append(key)
        assert values.setdefault(label, value) == value
        assert cubic.setdefault(label, third) == third
        assert (third == 0) == (design[key]["symmetric"] or label == "unknot")
    assert len(groups) == 118 and len(set(values.values())) == 116
    # Distinct mirrors with an already represented value of A are precisely
    # the handed pairs checked above. A zero cubic coefficient here always
    # comes with an independent proof of mirror symmetry.
    selected = {(values[k], cubic[k]) for k in groups}
    both = selected | {(a, -c) for a, c in selected}
    assert len(selected) == 118 and len(both) == 195
    peak_groups = [
        label
        for label, keys in groups.items()
        if set(keys) & (peaks.keys() | diagrams.keys())
    ]
    assert len(peak_groups) == len({values[k] for k in peak_groups}) == 108
    # Each intermediate child converges once around the symmetry-breaking
    # parent, hence inherits its knot throughout the certified child window.
    links = read("chua-doubled/intermediate-links.json")
    parents = read("chua-doubled/unknots.json")
    extra = {r["child"]: r["parent"] for r in links if r["proof"] == "classical chart"}
    assert extra == {k + "_CR": k for k in ("E05", "S08", "S11")}
    assert len(design.keys() | extra.keys()) == 541
    for child, parent in extra.items():
        assert parents[parent]["knot"] == named[parent]["knot"] == "unknot"
        groups["unknot"].append(child)
    assert sum(map(len, groups.values())) == 541
    return {
        "design_markers": len(design),
        "intermediate": list(extra),
        "markers": len(design) + len(extra),
        "knot_types": len(groups),
        "up_to_mirror": len(set(values.values())),
        "with_partners": len(both),
        "peak_types": len(peak_groups),
        "classes": [
            {
                "knot": name,
                "alexander_2_odd": values[name],
                "jones_3": cubic[name],
                "ids": keys,
            }
            for name, keys in groups.items()
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    print(json.dumps(classes(), indent=2))
