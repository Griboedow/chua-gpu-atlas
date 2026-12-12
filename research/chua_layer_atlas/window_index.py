"""One classical scan interval per represented component up to inversion."""

import math
from decimal import Decimal as D
from decimal import localcontext


def enclosure(s):
    m, e = map(D, s.strip("[]").split(" +/- "))
    if not (m.is_finite() and e.is_finite() and e >= 0):
        raise ValueError("invalid ball")
    return m - e, m + e


def inside64(low, high):
    a = float(low)
    if D(a) <= low:
        a = math.nextafter(a, math.inf)
    return D(a) < high


def normalized(row, proof, closure, counts=None, full_box=False):
    if closure not in (-1, 1):
        raise ValueError("bad closure")
    if "alpha" in row and (row["alpha"], row["h0"], row["h1"]) != ("9", "-9/7", "18/7"):
        raise ValueError("wrong controls")
    counts = counts or row
    signs = [row.get("lower_sign", -1), row.get("upper_sign", 1)]
    if not all(s in (-1, 1) for s in signs):
        raise ValueError("bad neutral marks")
    return {
        "id": row["id"],
        "proof": proof,
        "symmetric": closure == -1,
        "full_box": full_box,
        "peaks": counts["peaks"],
        "returns": counts["returns"],
        "beta_lower": row["beta_lower"],
        "beta_upper": row["beta_upper"],
        "width": row["width"],
        "neutral": [1, 1] if closure == -1 else signs,
    }


def compatible(a, b):
    with localcontext() as c:
        c.prec = 400
        for key in ("beta_lower", "beta_upper", "width"):
            low, high = enclosure(a[key])
            u, v = enclosure(b[key])
            if high < u or v < low:
                raise ValueError("disjoint certificates " + a["id"] + " " + key)
        if any(
            a[key] != b[key] for key in ("peaks", "returns", "symmetric", "neutral")
        ):
            raise ValueError("inconsistent orbit properties " + a["id"])


def layer_windows(read):
    """The aliases identify points. The five paths stay on the classical line."""
    direct = {}

    def add(entry):
        if entry["id"] in direct:
            compatible(direct[entry["id"]], entry)
            if direct[entry["id"]]["full_box"]:
                return
        direct[entry["id"]] = entry

    old = read("chua-width/verified.json")
    old["P75"] = read("chua-contrast/contrast.json")["P75"]
    for key, cert in old.items():
        add(
            normalized(
                {
                    "id": key,
                    "width": cert["width"],
                    "beta_lower": cert["lower"]["beta"],
                    "beta_upper": cert["upper"]["beta"],
                    "lower_sign": cert["lower"]["q"],
                    "upper_sign": cert["upper"]["q"],
                },
                "contrast" if key == "P75" else "width",
                cert["closure"],
                counts=cert,
            )
        )

    counts = {x["id"]: x for x in read("chua-classical/counts.json")}
    for folder in ("join", "symmetric"):
        ids = {x["id"] for x in read("chua-" + folder + "/barriers.json")}
        rows = read("chua-" + folder + "/classical.json")
        if len(rows) != len(ids) or {x["id"] for x in rows} != ids:
            raise ValueError("inconsistent chart list in " + folder)
        for row in rows:
            add(normalized(row, folder, -1, counts.pop(row["id"]), full_box=True))
    if counts:
        raise ValueError("unused orbit counts")

    sheets = {x["id"]: x for x in read("chua-classical/full.json")}
    widths = {x["id"]: x for x in read("chua-classical/full-widths.json")}
    for row in read("chua-classical/windows.json"):
        key = row["id"]
        sheet, proof = sheets.pop(key), widths.pop(key)
        if sheet["mesh"] != proof["mesh"] or not 0 <= sheet["ratio"] < 1:
            raise ValueError("unverified control box " + key)
        add(normalized(row, "classical", row["closure"], full_box=True))
    if sheets or widths:
        raise ValueError("unmatched control boxes")
    global_counts = {r["id"]: r for r in read("chua-classical/global-counts.json")}
    for key, entry in direct.items():
        if entry["full_box"]:
            counts = global_counts.pop(key)
            if (
                any(counts[k] != entry[k] for k in ("peaks", "returns"))
                or counts["checks"] <= 0
            ):
                raise ValueError("unverified global counts " + key)
    if global_counts:
        raise ValueError("unused global counts")
    for folder in ("last-cards", "doubled"):
        for row in read("chua-" + folder + "/classical.json"):
            add(normalized(row, folder, row.get("closure", 1)))
    # Prefer the chart with a full parameter box when both are available.
    pairs = [(r["card"], r["word"]) for r in read("chua-global/aliases.json")]
    pairs += [(r["a"], r["b"]) for r in read("chua-join/paths.json")]
    if len({v for pair in pairs for v in pair}) != 2 * len(pairs):
        raise ValueError("a second identification needs an explicit transitive closure")
    for a, b in pairs:
        if a in direct:
            compatible(direct[a], direct[b])
        if a in direct and direct[a]["full_box"] and not direct[b]["full_box"]:
            direct[b] = direct[a]
        else:
            direct[a] = direct[b]
    if len(direct) != 538 or len({r["id"] for r in direct.values()}) != 514:
        raise ValueError("incomplete window census")
    if sum(k == r["id"] and r["full_box"] for k, r in direct.items()) != 380:
        raise ValueError("missing full control proofs")
    return direct


def settings(l, L, h, H, width):
    """Shortest decimal and a near-optimal setting for symmetric beta drift."""
    for d in range(401):
        scale = 10**d
        k = math.floor(L * scale) + 1
        if k < h * scale:
            short = D(k).scaleb(-d)
            break
        if math.floor(l * scale) + 1 < H * scale:
            raise ValueError("ambiguous decimal grid test")
    else:
        raise ValueError("decimal setting exceeds precision budget")
    center = round((L + h) / 2, 8 - width.adjusted())
    # Round down, with strict slack at both ends.
    gap = min(center - L, h - center)
    radius = D(math.floor(gap.scaleb(7 - gap.adjusted())) - 1).scaleb(
        gap.adjusted() - 7
    )
    if not (
        L < center - radius
        and center + radius < h
        and 2 * radius > D(".999999") * width
        and L < short < h
    ):
        raise ValueError("insufficient precision for interior settings")
    return {
        "short_beta": str(short),
        "min_places": d,
        "center_beta": str(center),
        "center_radius": str(radius),
    }


def attach_window(record, row):
    """Check strict inclusion, width consistency and both rounding decisions."""
    with localcontext() as c:
        c.prec = 400
        l, L = enclosure(row["beta_lower"])
        h, H = enclosure(row["beta_upper"])
        w, W = enclosure(row["width"])
        if not (
            14 < l
            and L < D(record["beta"]) < h
            and H < D("14.7")
            and 0 < w <= W
            and w <= H - l
            and W >= h - L
        ):
            raise ValueError("inconsistent layer window " + record["id"])
        if record["window"]:
            a, z = enclosure(record["window"])
            if z < w or W < a:
                raise ValueError("disjoint width proofs for " + record["id"])
        if any(record[k] != row[k] for k in ("symmetric", "peaks", "returns")):
            raise ValueError("inconsistent window counts " + record["id"])
        fits = inside64(L, h)
        if inside64(l, H) != fits or record.get("binary64_inside") not in (None, fits):
            raise ValueError("ambiguous binary64 test " + record["id"])
        record.update(settings(l, L, h, H, W))
        record.update(
            width_floor=str(w),
            window=row["width"],
            window_chart=row["id"],
            window_proof=row["proof"],
            full_box=row["full_box"],
            neutral=row["neutral"],
            binary64_inside=fits,
            beta_lower=row["beta_lower"],
            beta_upper=row["beta_upper"],
        )
