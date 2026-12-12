"""Count incompatible global sink components from successful interval runs."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

from words import ROOT, mirror, reduce, rotate


def classes(records, quotient):
    polynomials = defaultdict(set)
    only_word = set()
    sym_word = set()
    link_pair = set()
    for r in records:
        w = r["word"]
        v = mirror(w)
        a, b = r["left"], r["right"]
        coeff = tuple((u, z) for u, z in r["coefficients"] or [])
        dual = tuple((-u, z) for u, z in reversed(coeff))
        if r["symmetric"]:
            assert (w, coeff) == (v, dual)
        if quotient:
            orientations = [min((w, coeff), (v, dual))]
            link_pair.add(tuple(sorted((a, b))))
        else:
            orientations = [(w, coeff), (v, dual)]
            link_pair.update([(a, b), (b, a)])
        for k, q in orientations:
            key = (k, r["symmetric"])
            only_word.add(k)
            sym_word.add(key)
            if q:
                polynomials[key].add(q)
    return {
        "link_pair": len(link_pair),
        "word": len(only_word),
        "symmetry": len(sym_word),
        "jones": sum(max(1, len(polynomials[k])) for k in sym_word),
    }


def include_aliases(rows):
    aliases = json.loads((ROOT / "results/chua-global/aliases.json").read_text())
    for pair in aliases:
        a, c, sign = pair["card"], pair["word"], pair["sign"]
        assert sign in (1, -1) and rows[a]["symmetric"] == rows[c]["symmetric"]
        for key in ("word", "outward"):
            w = rows[a][key]
            assert (w if sign == 1 else mirror(w)) == rows[c][key]
        if not rows[a]["coefficients"]:
            a, c = c, a
        coeff = rows[a]["coefficients"]
        if not coeff:
            continue
        if sign == -1:
            coeff = [[-k, v] for k, v in reversed(coeff)]
        if rows[c]["coefficients"]:
            assert rows[c]["coefficients"] == coeff
        else:
            rows[c].update(coefficients=coeff, coefficients_from=a)


def collect(cache, jones):
    rows = json.loads((ROOT / "results/chua-design/index.json").read_text())
    selected = set(json.loads((Path(__file__).parent / "diagrams.json").read_text()))
    out = {}
    for r in rows:
        key = r["id"]
        a = json.loads((cache / (key + ".json")).read_text())
        assert a.pop("id") == key
        w = a["word"]
        assert set(w) <= set("LRlr") and reduce(w) == w
        assert 0 < a["J"] == len(a["outward"])
        assert set(a["outward"]) <= set("LR") and rotate(a["outward"]) == a["outward"]
        if r["symmetric"]:
            assert a["outward"] == mirror(a["outward"])
        assert key not in out
        a.update(
            symmetric=r["symmetric"],
            left=w.count("L") - w.count("l"),
            right=w.count("R") - w.count("r"),
            coefficients=None,
        )
        if key in selected:
            d = json.loads((jones / (key + ".json")).read_text())
            assert d.pop("id") == key and d["coefficients"]
            a.update(d)
        out[key] = a
    assert selected <= out.keys()
    include_aliases(out)
    print(
        "different outward words",
        [k for k, a in out.items() if a["outward"] != a["word"]],
    )
    print(
        "range of J",
        min(r["J"] for r in out.values()),
        max(r["J"] for r in out.values()),
    )
    for src in ("card", "word", "peak", None):
        records = [out[r["id"]] for r in rows if src is None or r["source"] == src]
        print(
            src or "all",
            len(records),
            "polynomials",
            sum(bool(a["coefficients"]) for a in records),
        )
        for quotient in [False, True]:
            print(
                "modulo inversion" if quotient else "phase only",
                classes(records, quotient),
            )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--jones", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    data = collect(a.cache, a.jones)
    if a.out:
        a.out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(
            (ROOT / "results/chua-separation/words.json").read_text()
        )
