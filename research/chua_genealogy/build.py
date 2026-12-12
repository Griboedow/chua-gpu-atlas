"""Rebuild the graph and replay all comparisons from the archived enclosures."""

import argparse
import json
import re
from itertools import combinations
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results"
DEST = RESULTS / "chua-genealogy"
FORECAST = RESULTS / "chua-layer-forecast"


def read(name):
    return (RESULTS / name).read_text(encoding="utf-8")


def rows(name):
    data = read(name)
    if str(name).endswith(".jsonl"):
        return list(map(json.loads, data.splitlines()))
    return json.loads(data)


def index(data):
    out = {r["id"]: r for r in data if not r["id"].startswith("test_")}
    assert len(out) == sum(not r["id"].startswith("test_") for r in data)
    return out


def cyclic(v, m=None):
    """Minimum rotation, optionally including the inversion of the entire orbit."""
    v = tuple(v)
    candidates = [v] if m is None else [v, tuple(m - x for x in v)]
    return min(u[k:] + u[:k] for u in candidates for k in range(len(u)))


def code(v, lags=(2, 5)):
    """Input is one full period of successive signed x extrema, or their |x| ranks."""
    n = len(v)
    assert n >= 2 and n % 2 == 0
    cols = [d for d in lags if 2 * d != n]
    digits = []
    for i, x in enumerate(v):
        digit = 0
        for d in cols:
            y = v[(i + d) % n]
            assert abs(x) != abs(y)
            digit = 2 * digit + int(abs(x) > abs(y))
        digits.append(str(digit))
    return "".join(cyclic(digits))


def compare_words(w):
    # The arc indices follow the flow. Use only outward crossings of the two planes.
    arcs = sorted((i, j) for j in (0, 2) for i in w["cuts"][j][1 if j == 2 else 2])
    switches = cyclic([j // 2 for i, j in arcs], 1)
    extrema = w["extrema"]
    bands = cyclic([sum(k >= c[0] for c in w["cuts"]) for k in extrema], 3)
    return {
        "switches": "".join("−+"[i] for i in switches),
        "bands": "".join(map(str, bands)),
        "signed": cyclic(extrema, len(extrema) - 1),
    }


def span_terms(polynomial):
    terms = re.split(" [+-] ", polynomial)
    powers = [
        int(t.split("^")[1]) if "^" in t else (1 if "x" in t else 0) for t in terms
    ]
    assert len(set(powers)) == len(terms)
    return max(powers) - min(powers), len(terms)


def markers(registry):
    cards = index(rows(FORECAST / "cards.json"))
    base = index(rows(FORECAST / "isotopy_normalized.json"))
    shift = index(rows(FORECAST / "shift-knots.json"))
    voltage = index(rows(FORECAST / "voltage_marked.jsonl"))
    a, b = [index(rows(DEST / (s + ".jsonl"))) for s in ("base", "shifted")]
    assert len(cards) == 34
    assert all(t.keys() == cards.keys() for t in [a, b, registry, base, shift, voltage])
    out, changed = {}, []
    for key, c in cards.items():
        v, r, p = voltage[key], registry[key], base[key]
        assert c["normalized"] and c["polygon_sha256"] == p["sha256"]
        assert c["beta"] == p["beta"] == v["beta"] and v["levels"] == [-1, 0, 1]
        assert c["symmetric"] == r["symmetric"] and c["peaks"] == r["peak_count"]
        assert c["members"][0]["knot"] == p["knot"]
        for x, y in [(a[key], p), (b[key], shift[key])]:
            assert y["status"] == "certified" and x["beta"] == y["beta"]
            assert (
                x["offsets"] == y.get("offsets", [])
                and x["peaks"] == c["peaks"] == y["peaks"]
            )
            assert (x["inv"] == -1) == c["symmetric"] and x["inv"] in (-1, 1)
            assert x["gap_gt"] > 2e-10
            ranks = x["ranks"]
            assert sorted(ranks) == list(range(len(ranks))) and ranks[0] == 0
            full = ranks * (2 if c["symmetric"] else 1)
            assert len(full) == 2 * c["peaks"] == len(x["example"])
            assert code(full) == code(x["example"]) == code(a[key]["example"])
        if a[key]["ranks"] != b[key]["ranks"]:
            changed.append(key)
        out[key] = dict(
            peaks=c["peaks"],
            symmetric=c["symmetric"],
            beta=c["beta"],
            knots=[m["knot"] for m in c["members"]],
            jones=span_terms(p["jones"]),
            **compare_words(v["word"]),
            code=code(full),
            example=a[key]["example"],
            gap_gt=a[key]["gap_gt"],
        )
    stages = ("jones", "symmetric", "switches", "bands", "signed", "code")
    remaining = list(combinations(out, 2))
    stats = {}
    for k in stages:
        remaining = [(a, b) for a, b in remaining if out[a][k] == out[b][k]]
        stats[k] = 561 - len(remaining)
        if k == "signed":
            assert remaining == [("E02", "E07")]
    assert list(stats.values()) == [286, 398, 535, 558, 560, 561]
    assert len({c["code"] for c in out.values()}) == 34
    assert changed == ["A01", "A05", "P55", "P65", "P75", "P85"]
    assert voltage["E02"]["word"] == voltage["E07"]["word"]
    return out, stats, changed


def relations(registry):
    edges = {}
    off = {
        f"off{r['candidate_index']}": r
        for r in rows("chua-layer-atlas/offcenter-cycles.json")
    }
    for root, r in registry.items():
        for source in r["sources"]:
            src = source["id"]
            node, peaks = root, r["peak_count"]
            for e in reversed(source["chain"]):
                kind = e["type"]
                if kind == "fold_candidate":
                    continue
                assert kind in ("period_doubling", "symmetry_breaking")
                child = node + ("-PD" if kind == "period_doubling" else "-SB")
                if kind == "period_doubling":
                    peaks *= 2
                    assert e["daughter_period"] == 2 * e["parent_period"]
                    assert e["half_return_error"] < 5e-4
                else:
                    assert e["half_inversion_error"] < 5e-4
                edge = edges.setdefault(
                    child,
                    {
                        "root": root,
                        "parent": node,
                        "child": child,
                        "kind": kind,
                        "peaks": peaks,
                        "evidence": "numerical",
                        "estimates": [],
                    },
                )
                if edge["estimates"]:
                    assert abs(edge["estimates"][0]["beta"] - e["beta"]) < 1e-10
                edge["estimates"].append(dict(source=src, **e))
                node = child
            if src in off and node != root:
                rep = off[src]["canonical"]["representative"]
                assert rep["m0"] == -8 / 7 and rep["m1"] == -5 / 7 and rep["alpha"] == 9
                assert peaks == off[src]["peak_count"]
    boundary = rows("chua-layer-census/second-boundaries.json")["symmetry"]
    for root in ("S01", "S02", "S11"):
        estimates = (
            [{"source": "second-boundaries", "beta": boundary["beta"]}]
            if root == "S11"
            else []
        )
        child = root + "-SB"
        assert child not in edges
        edges[child] = {
            "root": root,
            "parent": root,
            "child": child,
            "kind": "symmetry_breaking",
            "peaks": registry[root]["peak_count"],
            "evidence": "numerical",
            "estimates": estimates,
        }
    return list(edges.values())


def links():
    for name in ("S01-daughters", "S02-daughters", "S02-S08"):
        cert = rows(f"chua-link-search/certificate-{name}-d140.json")
        assert cert["passed"] and cert["distinct_orbits_by_all_section_points"]
        assert all(r["passed"] for r in cert["records"]) and len(cert["records"]) == 2
        daughters = name.endswith("daughters")
        yield {
            "nodes": [name[:3] + "-SB"] if daughters else ["S02", "S08"],
            "orbits": [r["id"] for r in cert["records"]],
            "parameters": cert["parameters"],
            "relation": "zero-framed parallels" if daughters else "non-split",
            "linking_number": 0,
            "evidence": "certified at this point",
            "certificate": name,
        }


def sequences(cards):
    series = []
    for root, first in [
        ("S08", "S04 S05 S06 S07 P55 P65 P75 P85 P95 P105"),
        ("E05", "E03 E04 E05-n3 E05-n4 E05-n5"),
        ("S11", "S09 S10 S11-n3 S11-n4 S11-n5"),
        ("S06", "S06-k3 S06-k5 S06-k7"),
        ("S11-n3", "S11-n3-k3 S11-n3-k5 S11-n3-k7"),
    ]:
        nested = "-k" in first
        seq = []
        for n, key in enumerate([root] + first.split()):
            k = 2 * n + 1
            peaks = k * (35 if nested else cards[root]["peaks"])
            if key in cards:
                assert cards[key]["peaks"] == peaks
                beta = cards[key]["beta"]
            elif key in ("P95", "P105"):
                ref = rows(f"chua-return-geometry/{key}-reference.json")
                assert ref["id"] == key and int(key[1:]) == peaks
                beta = ref["beta"]
            else:
                folder = "nested-returns" if "-k" in key else "return-families"
                path = f"chua-{folder}/{key}"
                ref = rows(path + "-reference.json")
                assert rows(path + "-audit.json")["passed"] and ref["id"] == key
                assert ref["forecast_peaks"] == peaks
                if "-k" in key:
                    assert ref["block_count"] == k and ref["parent"] == root
                elif n:
                    assert ref["n"] == n and ref["organizer"] == root
                beta = ref["beta"]
            seq.append({"id": key, "k": k, "peaks": peaks, "beta": beta})
        series.append(
            {
                "root": root,
                "kind": "nested" if nested else "period adding",
                "evidence": "numerical",
                "members": seq,
            }
        )
    return series


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    registry = index(
        rows("chua-layer-prediction/extended-family-registry.json")["families"]
    )
    cards, stats, changed = markers(registry)
    graph = {
        "schema": 1,
        "cards": cards,
        "excluded": stats,
        "changed_absolute_order": changed,
        "events": relations(registry),
        "links": list(links()),
        "sequences": sequences(cards),
    }
    path = DEST / "graph.json"
    data = json.dumps(graph, ensure_ascii=False, separators=(",", ":")) + "\n"
    if args.check:
        assert data == read(path), "graph.json is stale"
    else:
        path.write_text(data, encoding="utf-8", newline="\n")
    print(len(cards), "signatures,", len(graph["events"]), "numerical edges,", stats)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
