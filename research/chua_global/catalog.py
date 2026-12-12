"""Compare atlas records with certified invariants, then audit the beta line."""

import argparse
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "results"


def data(name):
    return json.loads((ROOT / name).read_text())


ALIASES = {
    frozenset((r["card"], r["word"])): r["sign"]
    for r in data("chua-global/aliases.json")
}


def rotate(w):
    return min((w[i:] + w[:i] for i in range(len(w))), default="")


def invert(r):
    w = r["word"].translate(str.maketrans("LRlr", "RLrl"))
    if "outward" in r:
        r = dict(r, outward=rotate(r["outward"].translate(str.maketrans("LR", "RL"))))
    return dict(
        r,
        word=rotate(w),
        left=r["right"],
        right=r["left"],
        coefficients=[[-k, v] for k, v in reversed(r["coefficients"])]
        if r["coefficients"]
        else None,
    )


def mismatch(a, b):
    if a["symmetric"] != b["symmetric"]:
        return "symmetry"
    if (a["left"], a["right"]) != (b["left"], b["right"]):
        return "linking"
    if a["word"] != b["word"]:
        return "word"
    for key in ("J", "outward"):
        if key in a and key in b and a[key] != b[key]:
            return key
    if (
        a["coefficients"]
        and b["coefficients"]
        and a["coefficients"] != b["coefficients"]
    ):
        return "Jones"
    return None


def compare(rows, a, b, quotient=True):
    if a == b:
        return "identical record"
    results = [mismatch(rows[a], rows[b])]
    if quotient:
        results.append(mismatch(rows[a], invert(rows[b])))
    sign = ALIASES.get(frozenset((a, b)))
    if sign == 1 or (sign == -1 and quotient):
        if all(results):
            raise ValueError(f"alias conflicts with invariant for {a} {b}")
        return "same cycle" if sign == 1 else "same up to inversion"
    return "separate" if all(results) else "undecided"


def ball(s):
    v, e = map(Q, s.strip("[]").split(" +/- "))
    return (v - e, v + e)


def window_table():
    records = data("chua-width/verified.json")
    records["P75"] = data("chua-contrast/contrast.json")["P75"]
    intervals = {
        k: [ball(r[edge]["beta"]) for edge in ("lower", "upper")]
        for k, r in records.items()
    }
    for (lo, L), (h, H) in intervals.values():
        if L >= h or lo <= 14 or H >= Q(147, 10):
            raise ArithmeticError("endpoint outside domain")
    nested = []
    for a, c in combinations(intervals, 2):
        ((l, L), (h, H)), ((p, P), (q, Q1)) = intervals[a], intervals[c]
        if H < p or Q1 < l:
            continue
        if L < p and Q1 < h:
            nested.append([c, a])
        elif P < l and H < q:
            nested.append([a, c])
        else:
            raise ValueError(f"unresolved overlap {a} {c}")
    if nested != [["K61", "K5"]]:
        raise ValueError("unexpected nested windows")
    if records["K61"]["peaks"] == records["K5"]["peaks"]:
        raise ValueError("missing distinction")
    return {
        "charts": len(records),
        "phase_only": sum(1 if r["closure"] == -1 else 2 for r in records.values()),
        "unordered_pairs": len(records) * (len(records) - 1) // 2,
        "strict_containments": nested,
    }


def summary(rows):
    assert len(rows) == 538 and all(invert(invert(v)) == v for v in rows.values())
    out = {"beta_slice": window_table()}
    for name, q in [("selected_members", False), ("up_to_inversion", True)]:
        counts = Counter(compare(rows, a, b, q) for a, b in combinations(rows, 2))
        out[name] = {
            "pairs": sum(counts.values()),
            "separated": counts["separate"],
            "same": counts["same cycle"],
            "inverse": counts["same up to inversion"],
            "undecided": counts["undecided"],
        }
    ks = [k for k in rows if k.startswith("K")]
    assert len(ks) == 115 and all(
        compare(rows, a, b) == "separate" for a, b in combinations(ks, 2)
    )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ids", nargs="*")
    p.add_argument(
        "--phase-only",
        action="store_true",
        help="compare selected members without mirroring",
    )
    args = p.parse_args()
    words = data("chua-separation/words.json")
    if args.ids:
        if len(args.ids) != 2 or not all(i in words for i in args.ids):
            p.error("supply two valid IDs or none")
        a, c = args.ids
        output = {
            "result": compare(words, a, c, not args.phase_only),
            "direct": mismatch(words[a], words[c]),
            "inverted": None
            if args.phase_only
            else mismatch(words[a], invert(words[c])),
        }
    else:
        output = summary(words)
    print(json.dumps(output, indent=2))
