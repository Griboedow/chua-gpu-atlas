"""Audit or query every represented classical stability interval, up to inversion."""

import argparse
import json
from collections import Counter
from decimal import ROUND_CEILING, localcontext
from decimal import Decimal as D
from itertools import combinations

from design import build, read
from window_index import attach_window, enclosure, normalized


def supplement():
    result = []
    for src in read("chua-doubled/intermediate.json"):
        proof = normalized(src, "doubled", 1)
        record = read("chua-doubled/partners.json")[src["id"]]
        # These three branches break symmetry at the same primitive period.
        parent = src["id"].removesuffix("_CR")
        knots = read("chua-doubled/unknots.json")
        links = read("chua-doubled/intermediate-links.json")
        if (
            src["parent_closure"] != -1
            or knots[parent]["knot"] != "unknot"
            or not any(
                link["child"] == src["id"] and link["parent"] == parent
                for link in links
            )
        ):
            raise ValueError("unverified parent of " + src["id"])
        record.update(window=None, knot="unknot", topology="certified")
        attach_window(record, proof)
        record["rounded_beta"] = record["short_beta"]
        result.append(record)
    return result


def lookup(records, beta):
    if not beta.is_finite() or not 14 <= beta <= D("14.7"):
        raise ValueError("use a finite beta in [14, 14.7]")
    hits, uncertain = [], []
    with localcontext() as c:
        c.prec = 400
        for r in records:
            if r["id"] != r["window_chart"]:
                continue
            l, L = enclosure(r["beta_lower"])
            h, H = enclosure(r["beta_upper"])
            if L < beta < h:
                hits.append({k: r[k] for k in ("id", "peaks", "returns", "symmetric")})
            elif l < beta < H:
                uncertain.append(r["id"])
    return {
        "beta": str(beta),
        "represented_windows": hits,
        "near_endpoint": uncertain,
        "certified_cycles": sum(1 if r["symmetric"] else 2 for r in hits),
    }


def census(records, links, extra=()):
    with localcontext() as c:
        c.prec = 400
        by_id = {r["id"]: r["window_chart"] for r in [*records, *extra]}
        rows = {r["id"]: r for r in [*records, *extra] if r["window_chart"] == r["id"]}
        if (
            len(by_id) != 538 + len(extra)
            or len(rows) != 514 + len(extra)
            or set(by_id.values()) != rows.keys()
        ):
            raise ValueError("incomplete sample")
        touching = {(by_id[r["child"]], by_id[r["parent"]]) for r in links}
        if len(touching) != len(links):
            raise ValueError("duplicate contact")
        bounds = {
            k: (*enclosure(r["beta_lower"]), *enclosure(r["beta_upper"]))
            for k, r in rows.items()
        }
        contain, shared, separate = [], [], 0
        for a, b in combinations(sorted(rows, key=lambda k: bounds[k][0]), 2):
            _l, L, h, H = bounds[a]
            x, X, _y, Y = bounds[b]
            if L >= x:
                raise ValueError("lower edge order unresolved " + a + " " + b)
            if H < x:
                separate += 1
            elif Y < h:
                contain.append([b, a])
            elif (a, b) in touching and x <= H and X >= h:
                shared.append([a, b])
                touching.remove((a, b))
            else:
                raise ValueError("unaccounted pair " + a + " " + b)
        if touching or len({k for pair in contain for k in pair}) != 2 * len(contain):
            raise ValueError("unused adjacency or intersecting containment pairs")

        widths = {k: enclosure(r["window"]) for k, r in rows.items()}
        inner = {a for a, _ in contain}

        def length(keys):
            return [str(sum(widths[k][j] for k in keys)) for j in (0, 1)]

        errors = {}
        with localcontext() as ceil:
            ceil.prec = 10
            ceil.rounding = ROUND_CEILING
            for r in records:
                w, W = widths[r["window_chart"]]
                f = D(r["estimate"])
                # Evaluate the positive side of each endpoint bound upwards.
                errors[r["id"]] = max(f / w - 1, (W - f) / W)
        worst = max(errors, key=errors.get)
        w = widths[by_id[worst]][0]
        f = D(next(r["estimate"] for r in records if r["id"] == worst))
        if not (w - f > max(e for k, e in errors.items() if k != worst) * w):
            raise ValueError("largest error not isolated")
        if errors[worst] >= D("5.026e-6"):
            raise ValueError("three-point error exceeds the published bound")
        narrow = min(widths, key=lambda k: widths[k][0])
        wide = max(widths, key=lambda k: widths[k][0])
        for k, (low, high) in widths.items():
            if (k != narrow and low <= widths[narrow][1]) or (
                k != wide and high >= widths[wide][0]
            ):
                raise ValueError("width order unresolved")
        return {
            "records": len(records),
            "extra_windows": len(extra),
            "windows": len(rows),
            "including_partners": sum(
                1 if r["symmetric"] else 2 for r in rows.values()
            ),
            "all_control_windows": sum(r["full_box"] for r in rows.values()),
            "positive_gap": separate,
            "shared_endpoint": shared,
            "strict_containment": contain,
            "union": length(rows.keys() - inner),
            "at_least_two": length(inner),
            "sum_width": length(rows.keys()),
            "widest": wide,
            "narrowest": narrow,
            "no_binary64": sum(not r["binary64_inside"] for r in rows.values()),
            "decimal_places": dict(
                sorted(Counter(str(r["min_places"]) for r in rows.values()).items())
            ),
            "max_relative_error": {"record": worst, "upper": str(errors[worst])},
        }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--beta", type=D, help="exact decimal setting on the classical scan")
    p.add_argument("--export", action="store_true", help="print the regenerated audit")
    args = p.parse_args()
    records = build()
    extra = supplement()
    if args.beta is not None:
        result = lookup(records + extra, args.beta)
    else:
        links = read("chua-doubled/adjacency.json")
        result = census(records, links)
        result["supplement"] = extra
        result["combined"] = census(
            records, links + read("chua-doubled/intermediate-links.json"), extra
        )
        if not args.export and (
            result != read("chua-global/scan.json")
            or records != read("chua-design/index.json")
        ):
            raise ValueError("stale audit or design index")
    print(json.dumps(result, indent=2))
