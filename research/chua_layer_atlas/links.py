"""Recompute interval-certified knot and link diagrams from shooting seeds."""

import argparse
import json
from pathlib import Path

import regina
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from link_diagram import Circuit, project, ribbon

RESULTS = Path(__file__).resolve().parents[2] / "results"
MAIN = ("S02-S08", "S01-daughters", "S02-daughters", "F")
CONTROLS = (
    "S08-S11",
    "S08-S09",
    "S08-S10",
    "A06-S08",
    "A01",
    "A02",
    "A03",
    "A04",
    "A05",
    "A06",
    "E02",
    "E06",
    "E07",
)
SPANS = {"S02-S08": (60, 44), "S01-daughters": (76, 52), "S02-daughters": (124, 84)}


def convert(r, c, sgn):
    # The legacy format starts at x=0. Rotate to the first outward
    # switch and merge central runs, including the two ends of the word.
    p = mat([[0], [b(r["q"][0])], [b(r["q"][1])]])
    states, regions, times = [], [], []
    dt = [b(v) for v in r["q"][2:]]
    assert len(dt) == len(r["regions"]) and r["regions"][0] == r["regions"][-1] == 0
    for i, reg in enumerate(r["regions"]):
        if i and (reg or r["regions"][i - 1]):
            states.append([float(sgn * v) for v in p.entries()])
            regions.append(sgn * reg)
            times.append(float(dt[i]))
        elif i:
            times[-1] += float(dt[i])
        A, eq = c.field(b(r["beta"]), reg)
        p = eq + (A * dt[i]).exp() * (p - eq)
    times[-1] += float(dt[0])
    return {
        "id": ("-" if sgn < 0 else "") + r["id"],
        "beta": r["beta"],
        "inv": -1 if r["symmetric"] else 1,
        "states": states,
        "regions": regions,
        "t": times,
    }


def inputs(base, case):
    search = base / "chua-link-search"
    if case == "F":
        paths = [
            base / "chua-linked-attractors" / f"{s}-d90-n384.json"
            for s in ["F1a", "F1b", "F2a", "F2b"]
        ]
    elif case.endswith("daughters"):
        paths = [search / "daughters" / f"{case[:3]}-a1e-03-d90-n384.json"]
    elif "-" in case:
        suffix = "d90-n384" if case == "S02-S08" else "d60-n96"
        paths = [
            search / "overlaps" / case / f"{s}-{suffix}.json" for s in case.split("-")
        ]
    else:
        paths = [base / "chua-knot-atlas" / f"{case}-d60-n96.json"]
    src = [json.loads(path.read_text(encoding="utf-8")) for path in paths]
    params = {k: src[0][k] for k in ("alpha", "m0", "m1", "gamma")}
    assert all(r[k] == v for k, v in params.items() for r in src)
    c = Circuit(**params)
    rows = [convert(r, c, 1) for r in src]
    if case != "F":
        rows.extend(convert(r, c, -1) for r in src if not r["symmetric"])
    return rows, params


def reduce_link(d):
    link = regina.Link.fromPD(d["pd"]) if d["pd"] else regina.Link()
    if d["free_circles"]:
        link.insertLink(regina.Link(d["free_circles"]))
    assert link.isClassical() and link.countComponents() == len(d["visits"])
    regina.RandomEngine.reseedWithDefault()
    link.simplify()
    return link


def span(link):
    p = link.jones()
    # Regina uses sqrt(t) = A^-2.
    return 2 * (p.maxExp() - p.minExp())


def replay(case, base):
    rows, params = inputs(base, case)
    out = project(rows, params, tilt=1 if case == "S02-daughters" else 0)
    out["ids"] = [r["id"] for r in rows]
    link = reduce_link(out)
    assert link.linking() == 0 and not any(map(any, out["linking"]))
    if case in SPANS:
        from knots import analyze
        from spherogram import Link

        parts = [reduce_link(k) for k in out["knots"]]
        spans = (span(link), 4 + sum(map(span, parts)))
        assert spans == SPANS[case] and spans[0] != spans[1]
        out["joint_split_spans_A"] = spans
        out["component_types"] = [analyze(Link(k["pd"]))["knot"] for k in out["knots"]]
        out["result"] = "non-split"
        if case.endswith("daughters"):
            out["ribbon"] = ribbon(out)
            assert out["ribbon"] and out["ribbon"]["half_twists"]
            p = 3 if case.startswith("S01") else 5
            assert out["component_types"] == [f"T(2,-{p}) # T(2,{p})"] * 2
            out["result"] = "non-split, zero-framed parallels"
    else:
        if case == "E07":
            for h in range(3):
                if link.size() == 0:
                    break
                link.simplifyExhaustive(h)
                link.simplify()
        assert link.countDiagramComponents() == len(rows)
        if case not in ("A04", "A05"):
            assert link.size() == 0
        out["result"] = "unlink" if link.size() == 0 else "split"
    return out


if __name__ == "__main__":
    ctx.dps = 90
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--all", action="store_true", help="Include the 13 additional controls."
    )
    p.add_argument("--case", choices=MAIN + CONTROLS)
    p.add_argument(
        "--results", type=Path, default=RESULTS, help="Repository results directory."
    )
    p.add_argument(
        "--output", type=Path, help="Save PD codes and verification records as JSON."
    )
    a = p.parse_args()
    cases = [a.case] if a.case else (MAIN + CONTROLS if a.all else MAIN)
    records = {}
    for case in cases:
        out = records[case] = replay(case, a.results)
        print(
            case,
            len(out["pd"]),
            out["result"],
            out.get("joint_split_spans_A", ""),
            flush=True,
        )
    if a.output:
        a.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
