"""Find attracting Chua cycles by constraints. Standard library only."""

import argparse
import csv
import json
import re
from decimal import ROUND_DOWN, localcontext
from decimal import Decimal as D
from pathlib import Path

from window_index import attach_window, enclosure, layer_windows

RESULTS = Path(__file__).resolve().parents[2] / "results"
INDEX = RESULTS / "chua-design/index.json"


def read(path):
    return json.loads((RESULTS / path).read_text())


def table(path):
    with (RESULTS / path).open() as f:
        yield from csv.DictReader(f)


def clearance(beta, cert):
    """Strictly inside the connected open interval. Endpoints rounded inwards."""
    with localcontext() as c:
        c.prec = 400
        lo = enclosure(cert["lower"]["beta"])[1]
        hi = enclosure(cert["upper"]["beta"])[0]
        gap = min(D(beta) - lo, hi - D(beta))
        if gap <= 0:
            raise ValueError("center outside certified interior")
        c.prec = 4
        c.rounding = ROUND_DOWN
        return str(gap * D(".9999"))


def places(s):
    # Uniform nearest-decimal rounding error is at most 5*10^(-d-1).
    if not s:
        return None
    d = max(0, -D(s).adjusted() - 1)
    return d + int(D("5e-" + str(d + 1)) > D(s))


def build():
    boxes = read("chua-robust/boxes.json")
    more = read("chua-robust/more.json")
    widths = {
        r["id"]: r["interior"]
        for f in ("markers", "peaks")
        for r in read("chua-width/" + f + ".json")
    }
    proved = read("chua-width/verified.json")
    proved["P75"] = read("chua-contrast/contrast.json")["P75"]
    layers = layer_windows(read)
    peak_knots = read("chua-extended-knots/peaks.json")
    diagrams = read("chua-extended-knots/jones.json")
    extra_knots = read("chua-peak-knots/diagrams.json")
    if (
        len(extra_knots) != 106
        or extra_knots.keys() & peak_knots.keys()
        or len({r["alexander_2_odd"] for r in extra_knots.values()}) != 106
    ):
        raise ValueError("inconsistent new diagrams")
    if set(peak_knots) != {key for key in diagrams if key.startswith("K")}:
        raise ValueError("incomplete named peak witnesses")
    fox = read("chua-contrast/fox75.json")
    if (
        fox["id"] != "K75"
        or fox["status"] != "certified"
        or len(set(fox["colors"])) <= 1
    ):
        raise ValueError("missing Fox certificate")
    result = []

    def add(key, source, r, width, box=None):
        d = {
            k: r.get(k)
            for k in (
                "peaks",
                "returns",
                "symmetric",
                "knot",
                "beta",
                "x",
                "y",
                "z",
                "period",
                "radius",
                "beta_radius",
            )
        }
        d.update(
            id=key,
            source=source,
            estimate=width,
            window=None,
            topology="diagram" if d["knot"] else "unknown",
        )
        if box:
            if not box["polygon_sha256"] or any(
                box[k] != d[k]
                for k in (
                    "beta",
                    "knot",
                    "symmetric",
                    "peaks",
                    "returns",
                    "x",
                    "y",
                    "z",
                )
            ):
                raise ValueError("inconsistent tolerance record " + key)
            d.update(
                radius=box["radius"],
                beta_radius=box["beta_radius"],
                topology="certified",
            )
        if key in proved:
            cert = proved[key]
            if (cert["peaks"], cert["returns"], cert["closure"] == -1) != (
                d["peaks"],
                d["returns"],
                d["symmetric"],
            ):
                raise ValueError("inconsistent window " + key)
            d.update(window=cert["width"], binary64_inside=cert.get("binary64_inside"))
            if key in peak_knots:
                proof = peak_knots.pop(key)
                if proof["sha256"] != diagrams[key]["sha256"] or not proof["signature"]:
                    raise ValueError("inconsistent knot proof " + key)
                d.update(knot=proof["knot"], topology="certified")
            elif key in extra_knots:
                proof = extra_knots.pop(key)
                if (
                    not proof["signature"]
                    or len(proof["pd_sha256"]) != 64
                    or (key == "K75" and proof["determinant"] != 475)
                ):
                    raise ValueError("invalid diagram " + key)
                d.update(
                    determinant=proof["determinant"],
                    alexander_2_odd=proof["alexander_2_odd"],
                    diagram_sha256=proof["pd_sha256"],
                )
                if proof["knot"] == "nontrivial":
                    d.update(knot=None, topology="nontrivial")
                else:
                    d.update(knot=proof["knot"], topology="certified")
        row = layers.pop(key)
        attach_window(d, row)
        margin = clearance(
            d["beta"],
            {
                "lower": {"beta": row["beta_lower"]},
                "upper": {"beta": row["beta_upper"]},
            },
        )
        if D(margin) > D(d["beta_radius"]):
            d["beta_radius"] = margin
        if D(d["beta_radius"]) <= 0 or D(d["estimate"]) <= 0:
            raise ValueError(key)
        d.update(joint_places=places(d["radius"]), beta_places=places(d["beta_radius"]))
        with localcontext() as c:
            c.prec = 400
            rounded = format(D(d["beta"]), f".{d['beta_places']}f")
            if abs(D(rounded) - D(d["beta"])) > D(d["beta_radius"]):
                raise ValueError("unsafe decimal setting " + key)
            d["rounded_beta"] = rounded
        result.append(d)

    for key, box in boxes.items():
        add(key, "card", box, widths[key], box)
    words = {r["id"]: r for r in read("chua-design/words.json")}
    if more.keys() != words.keys():
        raise ValueError("incomplete critical word certificates")
    for name in ("predictions", "pair-55"):
        for a in table("chua-word-prediction/" + name + ".csv"):
            key = a["chart"] + "_" + a["word"]
            r = words.pop(key)
            if (
                a["beta"] != r["beta"]
                or a["period"] != r["period"]
                or a["interval"] != "passed"
                or a["comparison"] != "agree"
            ):
                raise ValueError("unverified marker " + key)
            r.update(
                peaks=int(a["peaks"]),
                returns=int(a["upward_returns"]),
                symmetric=a["symmetric"] == "True",
                knot=a["knot"],
                beta_radius="1e-85",
            )
            add(key, "word", r, r["interior"], more[key])
    counts = read("chua-design/returns.json")
    periods = {
        a["K"]: a["period"] for a in table("chua-layer-forecast/peak_windows.csv")
    }
    for line in (RESULTS / "chua-peak-search/peaks.jsonl").read_text().splitlines():
        p = json.loads(line)
        k = str(p["K"])
        y, z = p["yz"]
        r = {
            "peaks": p["K"],
            "returns": counts[k],
            "symmetric": p["inv"] == -1,
            "period": periods[k],
            "beta": p["beta"],
            "x": 1 if p["sides"][0] == "+" else -1,
            "y": y,
            "z": z,
            "beta_radius": "1e-155",
        }
        add("K" + k, "peak", r, widths["K" + k])
    if (
        layers
        or words
        or peak_knots
        or extra_knots
        or len(result) != 538
        or len({d["id"] for d in result}) != len(result)
    ):
        raise ValueError("incomplete or duplicate records")
    return result


def invert(d):
    """Apply central inversion. Listed connected sums are mirror pairs."""
    if d["symmetric"]:
        return d
    neg = lambda s: s[1:] if s.startswith("-") else "-" + s
    knot = d["knot"]
    if knot and " # " not in knot:
        knot = re.sub(r",(-?\d+)\)", lambda m: "," + neg(m[1]) + ")", knot)
    return dict(d, x=-d["x"], y=neg(d["y"]), z=neg(d["z"]), knot=knot, inverted=True)


def search(
    rows,
    *,
    peaks=None,
    returns=None,
    symmetry=None,
    knot=None,
    source=None,
    joint=None,
    beta_only=None,
    certified=False,
    order="joint",
    record=None,
):
    out = []
    for r in rows:
        if any(
            v is not None and r[k] != v
            for k, v in (
                ("peaks", peaks),
                ("returns", returns),
                ("symmetric", symmetry),
                ("source", source),
                ("id", record),
            )
        ):
            continue
        if certified and r["topology"] != "certified":
            continue
        if knot is not None and r["knot"] != knot:
            r = invert(r)
            if r["knot"] != knot:
                continue
        if joint is not None and (not r["radius"] or D(r["radius"]) < joint):
            continue
        if beta_only is not None and D(r["beta_radius"]) < beta_only:
            continue
        out.append(r)

    # Sort by the certified lower bound, then by the record's own clearance.
    def score(r):
        if order == "width":
            return D(r["width_floor"])
        return D(r["radius" if order == "joint" else "beta_radius"] or 0)

    return sorted(out, key=lambda r: (-score(r), -D(r["beta_radius"]), r["id"]))


def tolerance(s):
    if not re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,4})?", s):
        raise argparse.ArgumentTypeError("expected a positive decimal tolerance")
    n = D(s)
    if n <= 0:
        raise argparse.ArgumentTypeError("expected a positive decimal tolerance")
    return n


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--peaks", type=int)
    p.add_argument("--returns", type=int)
    p.add_argument("--record")
    p.add_argument("--knot")
    p.add_argument("--certified", action="store_true", help="require a certified knot")
    p.add_argument("--symmetry", choices=["yes", "no"])
    p.add_argument("--source", choices=["card", "word", "peak"])
    p.add_argument(
        "--joint",
        type=tolerance,
        help="independent absolute tolerance in all four parameters",
    )
    p.add_argument(
        "--beta-only",
        type=tolerance,
        help="separate guarantee with all other parameters fixed",
    )
    p.add_argument("--order", choices=["joint", "beta", "width"], default="joint")
    p.add_argument("--limit", type=int, default=5)
    p.add_argument(
        "--export", action="store_true", help="rebuild complete browser index on stdout"
    )
    args = vars(p.parse_args())
    if args.pop("export"):
        print(json.dumps(build(), separators=(",", ":")))
    else:
        limit = args.pop("limit")
        if limit < 1:
            p.error("limit must be positive")
        args["symmetry"] = {None: None, "yes": True, "no": False}[args["symmetry"]]
        matches = search(json.loads(INDEX.read_text()), **args)
        print(
            json.dumps({"matches": len(matches), "records": matches[:limit]}, indent=2)
        )
