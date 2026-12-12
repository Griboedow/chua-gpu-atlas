"""Draw the word14_23 marker branch up to its fold using the published samples."""

import argparse
import itertools
import json
from decimal import Decimal as D
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results/chua-layer-forecast"
NAVY, TEAL, ORANGE = "#142f49", "#00776e", "#b94c0d"


def read(path, approach):
    data = json.loads(path.read_text())
    checks = json.loads(approach.read_text())
    if not (
        checks["id"] == data["id"] == "word14_23"
        and checks["direction"] == data["direction"]
        and data["sample_columns"] == ["beta", "fraction"]
    ):
        raise ValueError("Expected the same word14_23 branch and direction")

    def center(text):
        return D(text.strip("[]").split()[0])

    points = [(D(beta), D(a)) for beta, a in data["samples"]]
    verified = [
        (center(row["marker_beta"]), D(row["fraction"])) for row in checks["checks"]
    ]
    # Only the published samples form the line. Check that the independently
    # verified markers occur among them to the precision printed in this file.
    samples = {a: beta for beta, a in points}
    if not (
        len(points) == data["chart_count"] + 1
        and all(p[0] < q[0] and p[1] < q[1] for p, q in itertools.pairwise(points))
        and D("14.540") < points[0][0] < points[-1][0] < D("14.555")
        and points[0][1] == 0 < points[-1][1] < 1
        and abs(points[0][0] - center(data["start_beta"])) < D("1e-24")
        and abs(points[-1][0] - center(data["fold_beta"])) < D("1e-24")
        and abs(points[-1][1] - center(data["fold_fraction"])) < D("1e-26")
        and len(verified) == 4
        and all(
            a in samples and abs(samples[a] - beta) < D("1e-24") for beta, a in verified
        )
    ):
        raise ValueError("Check the branch order, checkpoints and plot range")
    return points, verified


def figure(points, verified):
    def xy(beta, a):
        return round(88 + 530 * float(a), 2), round(
            390 - 19000 * float(beta - D("14.540")), 2
        )

    fold_beta, fold_a = points[-1]
    fx, fy = xy(fold_beta, fold_a)
    sx, sy = xy(*points[0])
    x0, y0 = xy(*verified[0])
    svg = [
        (
            '<svg xmlns="http://www.w3.org/2000/svg" width="656" height="510" viewBox="0 0 656 510" '
            'role="img" aria-labelledby="title desc">'
        ),
        '<title id="title">Fold on the word14_23 multiplier branch</title>',
        (
            f'<desc id="desc">The continuous branch starts at a = 0 and β ≈ {points[0][0]:.7f}. '
            f"It reaches a local maximum of a ≈ {fold_a:.9f} at β ≈ {fold_beta:.7f}. "
            "The full change, a = 1, remains unresolved. Four verified settings are listed.</desc>"
        ),
        '<rect width="656" height="510" fill="white"/>',
        f'<g font-family="Arial, Liberation Sans, sans-serif" fill="{NAVY}">',
    ]
    add = svg.append

    def label(x, y, text, size=19, anchor="start", bold=False, color=NAVY):
        weight = 700 if bold else 400
        add(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
            f'font-weight="{weight}" fill="{color}">{text}</text>'
        )

    label(22, 38, f"This branch turns near {fold_a:.3%}", 29, bold=True)
    label(630, 36, "word14_23", 19, "end")
    label(16, 80, "Setting β", 19, bold=True)
    label(fx, 80, f"Fold at a ≈ {fold_a:.8f}", 20, "middle", True, ORANGE)
    label(630, 80, "Target", 20, "end", True)
    for tick in range(14540, 14556, 5):
        beta = D(tick) / 1000
        _, y = xy(beta, 0)
        label(76, y + 6, f"{beta:.3f}", 18, "end")
        add(f'<path d="M88 {y}H618" stroke="#d8e1e6" stroke-width="1.3"/>')
    for tick in range(6):
        x = 88 + 106 * tick
        label(x, 417, f"{tick / 5:g}", 19, "middle")
        add(f'<path d="M{x} 390v6" stroke="#8fa3b1" stroke-width="1.5"/>')
    add('<path d="M88 105V390H618" stroke="#8fa3b1" stroke-width="1.5" fill="none"/>')
    add(
        f'<path d="M{fx} 88V390" stroke="{ORANGE}" stroke-width="1.8" stroke-dasharray="5 5"/>'
    )
    add(
        f'<path d="M618 88V390" stroke="{NAVY}" stroke-width="2" stroke-dasharray="6 5"/>'
    )

    # At full scale the last three checkpoints coincide to within a few pixels.
    # A single bracket links this part of the curve to the four precise settings.
    add(
        f'<path d="M{fx + 14} {fy}h8V{y0}h-8M{fx + 22} {(fy + y0) / 2}L363 160" '
        'stroke="#688393" stroke-width="1.8" fill="none"/>'
    )
    line = []
    for p in points:
        x, y = xy(*p)
        item = f"{x} {y}"
        if not line or line[-1] != item:
            line.append(item)
    add(
        f'<path d="M{"L".join(line)}" stroke="{TEAL}" stroke-width="4" '
        'stroke-linecap="round" stroke-linejoin="round" fill="none"/>'
    )
    add(f'<circle cx="{sx}" cy="{sy}" r="6" fill="{TEAL}"/>')
    label(sx + 16, sy + 7, "Start", 18, bold=True, color=TEAL)
    add(
        f'<circle cx="{x0}" cy="{y0}" r="5" fill="white" stroke="{TEAL}" stroke-width="3"/>'
    )
    add(f'<path d="M{fx} {fy}m0 -9l9 9 -9 9 -9 -9Z" fill="{ORANGE}"/>')

    add('<rect x="363" y="139" width="235" height="235" rx="10" fill="#eef4f7"/>')
    label(480, 168, "Verified settings", 20, "middle", True)
    label(378, 197, "a", 18, bold=True)
    label(583, 197, "β (rounded)", 18, "end", True)
    add('<path d="M378 206H583" stroke="#b6cbd3"/>')
    for i, (beta, a) in enumerate(verified):
        label(378, 231 + i * 29, f"{a:.5f}", 18)
        label(583, 231 + i * 29, f"{beta:.7f}", 18, "end")
    add('<path d="M378 332H583" stroke="#b6cbd3"/>')
    label(378, 359, "Fold", 18, bold=True, color=ORANGE)
    label(583, 359, f"{fold_beta:.7f}", 18, "end", True, ORANGE)
    label(353, 449, "Fraction a of the requested change", 20, "middle", True)
    label(
        328, 491, "This fold does not rule out other branches at a = 1.", 19, "middle"
    )
    add("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", type=Path, default=RESULTS / "branch-path.json")
    parser.add_argument("--approach", type=Path, default=RESULTS / "approach.json")
    parser.add_argument("--out", type=Path, default=RESULTS / "branch.svg")
    args = parser.parse_args()
    args.out.write_text(figure(*read(args.path, args.approach)), encoding="utf-8")
