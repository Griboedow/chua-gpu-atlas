"""Find attracting Chua cycles by constraints. Standard library only."""

import argparse
import csv
import json
import re
from decimal import ROUND_DOWN, localcontext
from decimal import Decimal as D
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results"
INDEX = RESULTS / "chua-design/index.json"


def read(path):
    return json.loads((RESULTS / path).read_text())


def table(path):
    with (RESULTS / path).open() as f:
        yield from csv.DictReader(f)


def enclosure(s):
    m, e = s.strip("[]").split(" +/- ")
    return D(m) - D(e), D(m) + D(e)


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


def layer_windows():
    """Verified classical slices. The underlying proofs use three free controls."""
    windows = {}
    for folder in ("chua-join", "chua-symmetric"):
        ids = {x["id"] for x in read(folder + "/barriers.json")}
        rows = read(folder + "/classical.json")
        if (
            len(rows) != len(ids)
            or {x["id"] for x in rows} != ids
            or ids & windows.keys()
        ):
            raise ValueError("inconsistent chart list in " + folder)
        for row in rows:
            if (row["alpha"], row["h0"], row["h1"]) != ("9", "-9/7", "18/7"):
                raise ValueError("expected classical controls for " + row["id"])
            windows[row["id"]] = row
    for alias in read("chua-global/aliases.json"):
        if alias["word"] in windows:
            windows[alias["card"]] = windows[alias["word"]]
    return windows


def attach_window(record, row):
    """Check that the marker is strictly inside and that both width proofs agree."""
    with localcontext() as c:
        c.prec = 400
        l, L = enclosure(row["beta_lower"])
        h, H = enclosure(row["beta_upper"])
        w, W = enclosure(row["width"])
        if not (
            record["symmetric"]
            and L < D(record["beta"]) < h
            and 0 < w <= W
            and w <= H - l
            and W >= h - L
        ):
            raise ValueError("inconsistent layer window " + record["id"])
        if record["window"]:
            a, z = enclosure(record["window"])
            if z < w or W < a:
                raise ValueError("disjoint width proofs for " + record["id"])
        record.update(
            window=row["width"],
            window_chart=row["id"],
            beta_lower=row["beta_lower"],
            beta_upper=row["beta_upper"],
        )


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
    layers = layer_windows()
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
            if key == "K75":
                d.update(knot="nontrivial (Fox 5)", topology="nontrivial")
            margin = clearance(d["beta"], cert)
            if D(margin) > D(d["beta_radius"]):
                d["beta_radius"] = margin
        if key in layers:
            attach_window(d, layers.pop(key))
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
    metrics = {"joint": "radius", "beta": "beta_radius", "width": "estimate"}
    return sorted(
        out, key=lambda r: (-D(r[metrics[order]] or 0), -D(r["beta_radius"]), r["id"])
    )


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
