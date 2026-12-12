"""Reproduce the 38-test beta error plot from the published forecast and accuracy data."""

import argparse
import csv
import json
from decimal import Decimal as D, ROUND_CEILING, localcontext
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results/chua-layer-forecast"
GROUPS = {
    "A": [f"A{i:02}" for i in range(1, 7)],
    "E": [f"E{i:02}" for i in range(1, 14)],
    "P": ["P55", "P65", "P75", "P85"],
    "S": [f"S{i:02}" for i in range(1, 12)],
    "Extra": ["test_e05", "test_n12", "test_n14", "test_s11"],
}
DELTA = dict(d_alpha=D("0.006"), d_m0=D("-0.00035"), d_m1=D("0.00027"))
NAVY, TEAL, ORANGE = "#142f49", "#00776e", "#c35411"


def interval(text):
    center, radius = text.strip("[]").split(" +/- ")
    return D(center), D(radius)


def read_errors(path, accuracy):
    records = json.loads(accuracy.read_text(encoding="utf-8"))
    precise = {r["id"]: r for r in records}
    expected = {key for group in GROUPS.values() for key in group}
    if len(precise) != len(records) or precise.keys() != expected:
        raise ValueError("Expected 38 distinct order-18 results")
    errors, steps = {}, []
    with path.open(newline="") as stream, localcontext() as ctx:
        ctx.prec = 80
        for row in csv.DictReader(stream):
            key = row["id"]
            base, _ = interval(row["marker"])
            target, rad = interval(row["shift_marker"])
            linear = base + sum(D(row[k]) * step for k, step in DELTA.items())
            first = abs(linear - target)
            # Use the upper endpoint of the printed ball, including its radius.
            with localcontext() as upper:
                upper.rounding = ROUND_CEILING
                tenth = sum(interval(row["beta_error_bound"]))
            # accuracy.json already provides an outward decimal upper endpoint.
            record = precise[key]
            high, radius = interval(record["marker_beta"])
            eighteenth = D(record["beta_error_upper"])
            if (
                record["order"] != 18 or record["digits"] != 110
                or tuple(map(D, record["offsets"])) != tuple(DELTA.values())
                or record["peaks"] != int(row["shift_peaks"])
                or record["returns"] != int(row["shift_returns"])
                or abs(high - target) > rad + radius
                or abs(D(record["predicted_beta"]) - high) + radius > eighteenth
                or abs(D(row["predicted_beta"]) - target) > tenth
            ):
                raise ValueError(f"Inconsistent targets or error bounds for {key}")
            if key in errors or not D("1e-42") < eighteenth < tenth < first < D("1e-2"):
                raise ValueError(f"Check the error data or axis range for {key}")
            errors[key] = first, tenth, eighteenth
            steps.append((int(row["steps"]), int(record["steps"])))
    if errors.keys() != expected:
        raise ValueError("Expected the 34 reference layers and four extra tests")
    ranges = [f"{min(series)}–{max(series)}" for series in zip(*steps)]
    return errors, ranges


def power(n):
    return "10" + str(n).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


def scientific(value, upper=False):
    with localcontext() as ctx:
        if upper:
            ctx.rounding = ROUND_CEILING
        number, exponent = format(value, ".2e").split("e")
    return f"{number} × {power(int(exponent))}"


def figure(errors, ranges):
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="656" height="616" viewBox="0 0 656 616" '
        'role="img" aria-labelledby="title desc">',
        '<title id="title">Absolute beta forecast error in 38 Chua tests</title>',
        '<desc id="desc">Each column shows the first-order error (circle) and verified '
        'upper bounds for order 10 (triangle) and order 18 (square). Precision and step '
        'counts also change. The vertical scale is logarithmic. Lower is better. '
        'P85 is highlighted. The last four tests are additional cases.</desc>',
        '<rect width="656" height="616" fill="white"/>',
        f'<g font-family="Arial, Liberation Sans, sans-serif" fill="{NAVY}">',
    ]
    add = svg.append

    def label(x, y, text, size=19, anchor="start", bold=False, color=NAVY):
        weight = 700 if bold else 400
        add(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
            f'font-weight="{weight}" fill="{color}">{text}</text>')

    def symbols(first, tenth, eighteenth):
        x, y = first
        u, v = tenth
        z, w = eighteenth
        add(f'<circle cx="{x}" cy="{y}" r="4.85" fill="white" stroke="{ORANGE}" stroke-width="2.8"/>'
            f'<path d="M{u} {v}m-6.5 -4.5h13l-6.5 11Z" fill="{TEAL}"/>'
            f'<rect x="{z-5}" y="{w-5}" width="10" height="10" fill="{NAVY}"/>')

    def y(value):
        return round(127 - 9.5 * (2 + float(value.log10())), 2)

    label(22, 36, "Absolute error in β", 29, bold=True)
    label(632, 35, "38 tests · log scale", 19, "end")
    symbols((30, 65), (226, 65), (435, 65))
    label(47, 72, "First-order error", 20, bold=True)
    label(243, 72, "Order 10 bound", 20, bold=True)
    label(452, 72, "Order 18 bound", 20, bold=True)
    label(47, 95, "Linear estimate", 17)
    label(243, 95, f"Binary64 · {ranges[0]} steps", 17)
    label(452, 95, f"110 digits · {ranges[1]} steps", 17)

    left, step = 80, 14.5
    for exponent in range(-2, -43, -4):
        top = y(D(10) ** exponent)
        label(68, top + 6, power(exponent), 19, "end")
        add(f'<path d="M80 {top}H631" stroke="#d8e1e6" stroke-width="1.3"/>')
    for group, keys in GROUPS.items():
        right = left + step * len(keys)
        add(f'<path d="M{left+3} 517H{right-3}" stroke="#91a7b3" stroke-width="2"/>')
        name = f"{group} ({len(keys)})"
        label((left + right) / 2, 542, name, 18, "middle", True)
        for i, key in enumerate(keys):
            x = left + step * (i + 0.5)
            first, tenth, eighteenth = errors[key]
            a, b, c = map(y, errors[key])
            add(f'<g><title>{key} · ≈ {scientific(first)} · ≤ {scientific(tenth, True)}'
                f' · ≤ {scientific(eighteenth, True)}</title>')
            if key == "P85":
                add(f'<path d="M{x} {a}V{c}" stroke="{NAVY}" stroke-width="3.5"/>')
                add(f'<path d="M{x} 137V{a-9}" stroke="{NAVY}" stroke-width="1.8"/>')
                add(f'<rect x="{x-30}" y="109" width="60" height="29" rx="6" fill="{NAVY}"/>')
                label(x, 130, key, 18, "middle", True, "white")
            else:
                add(f'<path d="M{x} {a}V{c}" stroke="#b8cbd2" stroke-width="1.8"/>')
            if key == "E09":
                label(x - 12, a + 6, key, 18, "end", True)
            symbols((x, a), (x, b), (x, c))
            add('</g>')
        left = right

    first, tenth, eighteenth = errors["P85"]
    add('<rect x="14" y="558" width="628" height="49" rx="8" fill="#eef4f7"/>')
    label(26, 590, "P85", 21, bold=True)
    symbols((89, 582), (263, 582), (454, 582))
    label(104, 590, "≈ " + scientific(first), 21, bold=True)
    label(278, 590, "≤ " + scientific(tenth, True), 21, bold=True)
    label(469, 590, "≤ " + scientific(eighteenth, True), 21, bold=True)
    add('</g></svg>')
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=RESULTS / "forecast.csv")
    parser.add_argument("--accuracy", type=Path, default=RESULTS / "accuracy.json")
    parser.add_argument("--out", type=Path, default=RESULTS / "errors.svg")
    args = parser.parse_args()
    args.out.write_text(figure(*read_errors(args.csv, args.accuracy)), encoding="utf-8")
