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


JOINS = {frozenset((r["a"], r["b"])): r["sign"] for r in data("chua-join/paths.json")}


def index():
    rows = data("chua-separation/words.json")
    for name, r in data("chua-extended-knots/jones.json").items():
        v = rows[name]
        if v["coefficients"] and v["coefficients"] != r["coefficients"]:
            raise ValueError(f"inconsistent Jones data for {name}")
        v["coefficients"] = r["coefficients"]
    for name, r in data("chua-partner/partner.json").items():
        assert not rows[name]["symmetric"]
        rows[name]["mixed"] = r["signs"]
    for name, v in data("chua-self/ratios.json").items():
        assert rows[name]["symmetric"]
        rows[name]["ratio"] = v
    for row in rows.values():
        assert row["outward"] == row["word"] and row["J"] == len(row["word"]) >= 3
    # An exclusion holds for every exact alias of a symmetric marker.
    # This includes the card pair S03 and S05, via their critical words.
    equivalent = {k: {k} for k, r in rows.items() if r["symmetric"]}
    for pair, sign in ALIASES.items():
        a, b = pair
        if a in equivalent:
            assert b in equivalent and sign == 1
            members = equivalent[a] | equivalent[b]
            for k in members:
                equivalent[k] = members
    for entry in data("chua-join/barriers.json") + data("chua-symmetric/barriers.json"):
        a = entry["id"]
        assert rows[a]["symmetric"]
        for b in entry["separate"]:
            assert a != b and rows[b]["symmetric"]
            assert equivalent[a].isdisjoint(equivalent[b])
            for i in equivalent[a]:
                for j in equivalent[b]:
                    rows[i].setdefault("excludes", []).append(j)
                    rows[j].setdefault("excludes", []).append(i)
    for k, row in rows.items():
        row["id"] = k
        if "excludes" in row:
            row["excludes"] = sorted(set(row["excludes"]))
    return {
        "words": rows,
        "aliases": data("chua-global/aliases.json"),
        "paths": [
            {k: r[k] for k in ("a", "b", "sign")} for r in data("chua-join/paths.json")
        ],
    }


def supplementary_words():
    result = {}
    for key, r in data("chua-doubled/partners.json").items():
        w = r["word"]
        assert key == r["id"] and not r["symmetric"]
        result[key] = {
            "id": key,
            "word": w,
            "outward": w,
            "J": len(w),
            "left": w.count("L"),
            "right": w.count("R"),
            "symmetric": False,
            "mixed": r["signs"],
            "coefficients": None,
        }
    assert len(result) == 3
    return result


def rotate(w):
    return min((w[i:] + w[:i] for i in range(len(w))), default="")


def invert(r):
    w = r["word"].translate(str.maketrans("LRlr", "RLrl"))
    if "mixed" in r:
        r = dict(r, mixed=r["mixed"][::-1])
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
    for key in ("mixed", "ratio"):
        if key in a and key in b and a[key] != b[key]:
            return key
    if b.get("id") in a.get("excludes", []) or a.get("id") in b.get("excludes", []):
        return "barrier"
    return None


def compare(rows, a, b, quotient=True):
    if a == b:
        return "identical record"
    direct = mismatch(rows[a], rows[b])
    inverted = mismatch(rows[a], invert(rows[b])) if quotient and direct else None
    pair = frozenset((a, b))
    sign = ALIASES.get(pair) or JOINS.get(pair)
    if sign == 1 or (sign == -1 and quotient):
        if mismatch(rows[a], rows[b] if sign == 1 else invert(rows[b])):
            raise ValueError(f"connection conflicts with invariant for {a} {b}")
        if pair in JOINS:
            return "connected" if sign == 1 else "connected after inversion"
        return "same cycle" if sign == 1 else "same up to inversion"
    return "separate" if direct and (not quotient or inverted) else "undecided"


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


def partition(rows, quotient):
    """Audit the unresolved blocks. Never infer a connection by agreement."""
    counts = Counter()
    groups = {}
    unions = {}
    for a in rows:
        groups[a] = unions[a] = frozenset([a])

    def join(d, a, b):
        g = d[a] | d[b]
        for k in g:
            d[k] = g

    for a, b in combinations(rows, 2):
        result = compare(rows, a, b, quotient)
        counts[result] += 1
        if result != "separate":
            join(groups, a, b)
            if result != "undecided":
                join(unions, a, b)
    # With incomplete data this equality need not hold. Verify it before
    # reporting the class bounds or treating a block as pairwise unresolved.
    blocks = sorted(sorted(g) for g in set(groups.values()))
    unresolved = []
    for group in blocks:
        assert all(
            compare(rows, a, b, quotient) != "separate"
            for a, b in combinations(group, 2)
        )
        parts = sorted(sorted(g) for g in {unions[k] for k in group})
        if len(parts) > 1:
            assert all(rows[k]["symmetric"] for k in group)
            unresolved.append(parts)
    assert (
        sum(len(a) * len(b) for block in unresolved for a, b in combinations(block, 2))
        == counts["undecided"]
    )
    return {
        "pairs": sum(counts.values()),
        "separated": counts["separate"],
        "same": counts["same cycle"],
        "inverse": counts["same up to inversion"],
        "connected": counts["connected"],
        "connected_inverse": counts["connected after inversion"],
        "undecided": counts["undecided"],
        "min_components": len(blocks),
        "max_components": len(set(unions.values())),
    }, unresolved


def summary(rows):
    assert len(rows) in (538, 541) and all(
        invert(invert(v)) == v for v in rows.values()
    )
    out = {"beta_slice": window_table()}
    direct, u = partition(rows, False)
    quotient, v = partition(rows, True)
    assert u == v
    out.update(selected_members=direct, up_to_inversion=quotient)
    # All unresolved groups are symmetric. On asymmetric entries both
    # orientations are distinguished, including a record's own partner.
    asym = {k: r for k, r in rows.items() if not r["symmetric"]}
    assert all(mismatch(r, invert(r)) for r in asym.values())
    assert all(
        mismatch(a, b) or mismatch(a, invert(b))
        for a, b in combinations(asym.values(), 2)
    )
    asym_classes = partition(asym, True)[0]
    assert asym_classes["undecided"] == 0
    count = asym_classes["min_components"]
    out["asymmetric"] = {
        "entries": len(asym),
        "up_to_inversion": count,
        "both_partners": 2 * count,
    }
    out["with_all_partners"] = {
        k: quotient[k] + count for k in ("min_components", "max_components")
    }
    out["unresolved_blocks"] = v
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
    p.add_argument(
        "--write", action="store_true", help="refresh comparison.json and the web index"
    )
    p.add_argument("--extended", action="store_true", help="include three CR pairs")
    args = p.parse_args()
    if args.ids and args.write:
        p.error("use --write without IDs")
    payload = index()
    words = payload["words"]
    if args.extended or args.ids:
        words.update(supplementary_words())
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
    if args.extended and not args.ids:
        del output["beta_slice"]  # Historical comparison of the 116 initial windows.
        output["words"] = supplementary_words()
    if args.write and args.extended:
        (ROOT / "chua-global/extended.json").write_text(
            json.dumps(output, indent=2) + "\n"
        )
    elif args.write:
        folder = ROOT / "chua-global"
        (folder / "comparison.json").write_text(json.dumps(output, indent=2) + "\n")
        (folder / "index.json").write_text(
            json.dumps(payload, separators=(",", ":")) + "\n"
        )
    else:
        print(json.dumps(output, indent=2))
