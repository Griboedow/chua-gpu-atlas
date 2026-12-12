"""Test whether two voltage records can obey the same linear receiver.

The mathematical certificate only needs the archived column bounds, the
two display scales and a clock interval. With --image also check the source
digest, extract those bounds and reproduce the separate numerical controls.
"""

import csv
import hashlib
import json
from argparse import ArgumentParser
from pathlib import Path

from flint import arb as B
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results/chua-lab"
SOURCE = ROOT / "results/chua-saddle-period/figure10-ratios.json"
# Cells are indexed in 1/10000 dimensionless time units per horizontal pixel.
# The same measurement need only violate the span test at one pair of times.
GROUPS = (
    (600, 630, 690, 704, "8.90"),
    (630, 650, 689, 703, "8.70"),
    (650, 670, 688, 702, "8.00"),
    (670, 690, 687, 701, "7.20"),
    (690, 700, 687, 701, "6.75"),
    (700, 710, 686, 701, "6.30"),
)
COLS = range(590, 705)


def box(a, b):
    return B(a).union(B(b))


def voltage_envelope(rows, pad=4):
    # Hardware plot top and bottom at 376.5 and 696.5. The common zero
    # position drops out of all the differences used in the proof.
    if [col for col, _, _ in rows] != list(COLS):
        raise ValueError("Incomplete horizontal coverage")
    return {
        col: (B("536.5") - box(first - pad, last + pad)) / 16
        for col, first, last in rows
    }


def span_test(volts, i, j, dt, beta, gamma, slices):
    """Enclose (I(t_i)-I(t_j))/(1+exp(-aT)) at T=6 pi / omega.

    Pixel p contains the half-open strip [p-1/2,p+1/2). Each complete or
    partial strip contributes an interval enclosing the kernel times the
    input difference times the strip's length. No interpolation assumption.
    """
    if slices <= 0 or slices % 2:
        raise ValueError("Use an even number of subdivisions")
    a = (1 + gamma) / 2
    omega = (beta + gamma - a * a).sqrt()
    if not (dt > 0 and omega > 0 and a > 0):
        raise ValueError("Need positive clock and underdamped receiver")
    T = 6 * B.pi() / omega
    lag = T / dt
    total = B(0)
    width = B(1) / slices
    k = 0
    while True:
        u = B(k) / slices
        if u >= lag:
            break
        # The kernel is evaluated on the FULL subinterval. When the lag
        # straddles the interval, the integration measure may include 0.
        length = (lag - u).max(B(0)).min(width) * dt
        tau = (u + box(0, 1) * width) * dt
        sn, cs = (omega * tau).sin_cos()
        h = (-a * tau).exp() * (cs + ((gamma - a) / omega) * sn)
        p = (k + slices // 2) // slices
        total += (volts[i - p] - volts[j - p]) * h * length
        k += 1
    return total / (1 + (-a * T).exp())


def certificate(rows, slices=24, bits=96):
    records = []
    with ctx.workprec(bits):
        beta = box("12.1812", "12.2790")
        gamma = box("0.04328", "0.04363")
        volts = voltage_envelope(rows)
        previous = 600
        for start, end, i, j, goal in GROUPS:
            if start != previous or start >= end:
                raise ArithmeticError("Gap in calibration cover")
            previous = end
            lo = B(100)
            worst = None
            for n in range(start, end):
                dt = box(n, n + 1) / 10000
                span = span_test(volts, i, j, dt, beta, gamma, slices)
                if not span > B(goal):
                    raise ArithmeticError(f"Failed at {n}, {span} vs {goal}")
                if span.lower() < lo:
                    lo = span.lower()
                    worst = n
            records.append(
                {
                    "clock_indices": [start, end],
                    "positive_column": i,
                    "negative_column": j,
                    "verified_strict_lower_V": goal,
                    "smallest_computed_lower_endpoint_V": lo.str(12),
                    "cell_of_smallest_lower_endpoint": worst,
                }
            )
        if previous != 710:
            raise ArithmeticError("Missing right endpoint")
        # A digital plot may omit intersample maxima. Check the bound
        # derived in the report using the broadest time step.
        h = B("0.011")
        c = 1 - h * gamma
        e0 = (h * beta * 3 + gamma * (6 + h * 13)) / c
        e1 = (beta + gamma) * h * h / (4 * c)
        rate = (26 + e0) / (1 - h / 2 - e1)
        if not (c > 0 and 1 - h / 2 - e1 > 0 and rate < 28):
            raise ArithmeticError("Invalid between-sample bound")
        return {
            "source_sha256": json.loads(SOURCE.read_text())["source_sha256"],
            "slices_per_pixel": slices,
            "bits": bits,
            "clock_cells": previous - 600,
            "span_tests": records,
            "sample_gap_upper": "0.011",
            "sampled_span_upper_V_with_interpolation": "6.154",
        }


def source_image(path):
    import numpy as np
    from PIL import Image

    if (
        hashlib.sha256(path.read_bytes()).hexdigest()
        != json.loads(SOURCE.read_text())["source_sha256"]
    ):
        raise ValueError(
            "Use the publisher's 1200-pixel image identified by the digest"
        )
    with Image.open(path) as f:
        image = np.asarray(f.convert("RGB"))
    # Select dark near-neutral pixels. Axes and annotation are outside the
    # crop for the archived hardware columns.
    return (image.max(axis=2) < 190) & (np.ptp(image, axis=2) < 25)


def extract(ink):
    import numpy as np

    rows = []
    for col in COLS:
        yy = np.nonzero(ink[380:693, col])[0] + 380
        if not len(yy):
            raise ValueError("Missing ink")
        rows.append((col, int(yy.min()), int(yy.max())))
    return rows


def replay(ink, panel, dt):
    """Independent point prediction and comparison to a rendered portrait.

    These values are numerical diagnostics. No fitted gains or clock offsets.
    """
    import numpy as np
    from scipy.signal import lsim
    from scipy.spatial import cKDTree

    if panel == "a":
        top, bottom, left, right = 15, 327, 32, 716
        mid, rows_per_unit = 170.5, 20
        xl, xr, yt, yb, xmax, ymax = 775.5, 1097, 12.5, 332.5, 8, 6
        beta, gamma = 12.23, 0.0435
        ink = ink.copy()
        ink[:80, :95] = False  # x label
    else:
        top, bottom, left, right = 380, 693, 45, 718
        mid, rows_per_unit = 536.5, 16
        xl, xr, yt, yb, xmax, ymax = 782.5, 1158, 378.5, 698.5, 10, 3
        beta, gamma = 12.230119316022803, 0.043457276757441425
        ink = ink.copy()
        ink[:429, :130] = False  # U1 label
    columns = ink[top:bottom, left:right].T
    x = np.array(
        [(mid - top - np.median(np.nonzero(c)[0])) / rows_per_unit for c in columns]
    )
    n = len(x)
    time = np.linspace(0, n - 1, (n - 1) * 12 + 1)
    first = np.interp(time, np.arange(n), x)
    system = ([[-1, 1], [-beta, -gamma]], [[1], [0]], [[1, 0]], [[0]])
    _, second, _ = lsim(system, first, time * dt)
    keep = time * dt >= 12
    first, second = first[keep], second[keep]
    px = (xl + xr) / 2 + first * (xr - xl) / (2 * xmax)
    py = (yt + yb) / 2 - second * (yb - yt) / (2 * ymax)
    yi, xi = np.nonzero(ink)
    sel = (xi > xl + 5) & (xi < xr - 5) & (yi > yt + 5) & (yi < yb - 5)
    sel &= ~((xi < xl + 60) & (yi < yt + 45))  # y or U2 label
    sel &= ~((xi > xr - 60) & (yi > yb - 45))  # x or U1 label
    outline = cKDTree(np.column_stack([xi[sel], yi[sel]]))
    errors = outline.query(np.column_stack([px, py]))[0]
    return {
        "panel": panel,
        "clock_per_column": round(dt, 9),
        "receiver_span": round(float(np.ptp(second)), 4),
        "display_height": 2 * ymax,
        "fraction_within_three_pixels": round(float(np.mean(errors <= 3)), 4),
        "rms_pixel_distance": round(float(np.sqrt(np.mean(errors**2))), 4),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--image", type=Path)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    with (RESULTS / "columns.csv").open(newline="") as src:
        reader = csv.reader(src)
        next(reader)
        rows = [tuple(map(int, row)) for row in reader]
    if args.image:
        ink = source_image(args.image)
        if extract(ink) != rows:
            raise ValueError("Archived pixel bounds differ from the source image")
    report = certificate(rows, 48, 160) if args.refine else certificate(rows)
    if args.image:
        report["numerical_controls"] = [
            replay(ink, "a", 40 / 689.5),
            replay(ink, "b", 11255 / (679 * 245.068)),
            replay(ink, "b", 218 * 2.5 / (34.56 * 245.068)),
        ]
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
