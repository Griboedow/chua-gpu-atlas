"""Predict an atlas layer's window, counts and topology at a fixed control triple."""

import argparse
import json
import re
import sys
from decimal import localcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from design import RESULTS, read
from window_index import enclosure, settings

CLASSICAL = (Fraction(9), Fraction(-9, 7), Fraction(18, 7))


@lru_cache(maxsize=1)
def knot_data():
    """Each class is determined here by two signed and unsigned invariants."""
    census = read("chua-peak-knots/classes.json")
    codes = {
        key: row["signature"]
        for file in (
            "chua-extended-knots/diagrams.json",
            "chua-extended-knots/peaks.json",
            "chua-peak-knots/diagrams.json",
        )
        for key, row in read(file).items()
    }
    # The three symmetry-breaking children inherit the unknot.
    codes.update(dict.fromkeys(census["intermediate"], "a"))
    result = {}
    for group in census["classes"]:
        for key in group["ids"]:
            result[key] = dict(
                regina_signature=codes[key],
                alexander_2_odd=group["alexander_2_odd"],
                jones_3=group["jones_3"],
            )
    if len(codes) != 541 or codes.keys() != result.keys():
        raise ValueError("incomplete diagram archive")
    return result


def predict(record, values=CLASSICAL, folder=None, decay=False):
    """Use only the published summaries on the classical scan unless decay is requested."""
    if len(values) != 3 or not all(isinstance(x, Fraction) for x in values):
        raise ValueError("specify three exact rational controls")
    key = record["window_chart"]
    proof = record["window_proof"]
    if tuple(values) == CLASSICAL and not decay:
        result = {k: record[k] for k in ("beta_lower", "beta_upper")}
        result.update(width=record["window"], alpha="9", h0="-9/7", h1="18/7")
    else:
        if not record["full_box"]:
            raise ValueError(f"{key} has a classical scan certificate only")
        if folder is None:
            raise ValueError("supply --cache with the verified chart files")
        if not __debug__:
            raise ValueError("interval checks require enabled Python assertions")
        sys.path.insert(0, str(RESULTS.parent / "research/chua_classical"))
        from query import query
        from repeated_window_at import calc
        from window_at import data
        from window_at import query as short

        if proof == "join":
            result = short(data(folder / "chua-roots.json"), key, values, decay)
        elif proof == "symmetric":
            result = calc(key, folder / "symfinal", values, decay)
        elif proof == "classical":
            result = query(key, folder / "clproof", folder / "classline", values, decay)
        else:
            raise ValueError("unrecognized chart")
    with localcontext() as c:
        c.prec = 400
        l, L = enclosure(result["beta_lower"])
        h, H = enclosure(result["beta_upper"])
        w, W = enclosure(result["width"])
        if not (l <= L < h <= H and 0 < w <= W and h - L <= W and H - l >= w):
            raise ArithmeticError("inconsistent endpoint enclosures")
        result.update(settings(l, L, h, H, W))
    # A primitive strict orbit moves by a C1 isotopy. The displayed knot
    # name retains the evidence level and the orientation of the source.
    for field in (
        "id",
        "window_chart",
        "window_proof",
        "full_box",
        "peaks",
        "returns",
        "symmetric",
        "neutral",
        "knot",
        "topology",
        "determinant",
        "alexander_2_odd",
        "diagram_sha256",
    ):
        if field in record:
            result[field] = record[field]
    result.update(knot_data()[record["id"]])
    result["outward_word"] = record["word"]
    result["J"] = len(record["word"])
    return result


def records():
    rows = read("chua-design/index.json") + read("chua-global/scan.json")["supplement"]
    result = {r["id"]: r for r in rows}
    labels = (
        read("chua-global/index.json")["words"]
        | read("chua-global/extended.json")["words"]
    )
    if result.keys() != labels.keys():
        raise ValueError("inconsistent layers")
    for key, r in result.items():
        r["word"] = labels[key]["word"]
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ids", nargs="+", help="one or more orbit IDs")
    p.add_argument(
        "--controls", nargs=3, metavar=("alpha", "h0", "h1"), default=CLASSICAL
    )
    p.add_argument("--cache", type=Path, help="directory with replay outputs")
    p.add_argument(
        "--decay", action="store_true", help="also estimate the local attraction rates"
    )
    args = p.parse_args(
        [" " + v if re.match(r"^-[.0-9]", v) else v for v in sys.argv[1:]]
    )
    rows = records()
    try:
        values = tuple(Fraction(v) for v in args.controls)
        out = [predict(rows[name], values, args.cache, args.decay) for name in args.ids]
        print(json.dumps(out, indent=2, allow_nan=False))
    except (
        OSError,
        ValueError,
        TypeError,
        IndexError,
        KeyError,
        ArithmeticError,
        AssertionError,
        ImportError,
    ) as err:
        p.error(
            f"No certified result ({err or 'check interval precision and chart files'})."
        )
