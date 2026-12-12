"""Combine the two-obstacle word and polynomial checks on one validated cycle."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import regina
from words import ROOT, ctx, cycle, solve

# isort: split
from knots import to_regina
from polygon import integer_diagram
from robust import polygon


def check(args):
    record, row = args
    name = record["id"]
    if record["source"] == "word":
        a, w = name.split("_")
        row = solve(w, a)
    assert row["id"] == name and row["beta"] == record["beta"]
    ctx.dps = 110
    arcs = []
    _, cert = cycle(row, arcs)
    assert record["peaks"] == cert["full_period_x_maxima"]
    verts, digest = polygon(row, arcs)
    for view in (3, 1, 2, 0):
        try:
            L = integer_diagram(verts, view)
        except ValueError:
            continue
        if row["states"][0][0] != record["x"] and L.crossings:
            L = L.mirror()
        G = to_regina(L)
        assert G.countComponents() == 1 and G.isClassical()
        regina.RandomEngine.reseedWithDefault()
        G.simplify()
        if G.size() > 60:
            continue
        P = G.jones()
        coeff = [
            [i, int(str(P[i]))]
            for i in range(P.minExp(), P.maxExp() + 1)
            if str(P[i]) != "0"
        ]
        return {"id": name, "sha256": digest, "projection": view, "coefficients": coeff}
    raise ArithmeticError("No usable diagram for " + name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--roots", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--resume", action="store_true")
    a = p.parse_args()
    roots = {r["id"]: r for r in json.loads(a.roots.read_text())}
    a.cache.mkdir(parents=True, exist_ok=True)
    data = {
        r["id"]: r
        for r in json.loads((ROOT / "results/chua-design/index.json").read_text())
    }
    selected = json.loads((Path(__file__).parent / "diagrams.json").read_text())
    assert len(set(selected)) == len(selected)
    with ProcessPoolExecutor(a.jobs) as pool:
        future = {}
        for key in selected:
            out = a.cache / (key + ".json")
            if a.resume and out.exists():
                continue
            future[pool.submit(check, (data[key], roots.get(key)))] = out
        errors = []
        for job in as_completed(future):
            try:
                result = job.result()
                future[job].write_text(json.dumps(result) + "\n")
                print(result["id"], result["coefficients"], flush=True)
            except (ArithmeticError, AssertionError, ValueError) as exc:
                errors.append(future[job].stem)
                print("error", future[job], str(exc), flush=True)
        if errors:
            raise SystemExit(errors)


if __name__ == "__main__":
    main()
