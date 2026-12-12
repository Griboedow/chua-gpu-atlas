"""Estimate from x alone and score against withheld parameters and coordinates."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

if __package__:
    from .identify import NAMES, fit
else:
    from identify import NAMES, fit

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "results/chua-knot-atlas"
STARTS = {
    "right": ([8.41, 12.23, 0.0435, -1.366, -0.12], [0.55, -0.36, 0]),
    "outer": ([8.41, 12.23, 0.0435, -1.366, -0.12], [-10.65, -10.05, 0]),
    "scroll": ([9, 100 / 7, 0, -8 / 7, -5 / 7], [0.7, 0, 0]),
    "off-slice": ([10.25, 15.9, 0.05, -1.12, -0.68], [0.7, 0, 0]),
}


def sample(name):
    if name in STARTS:
        p, init = STARTS[name]
        a, b, g, m, n = p

        def f(t, r):
            x, y, z = r
            return [
                a * (y - (1 + n) * x - (m - n) * min(1, max(-1, x))),
                x - y + z,
                -b * y - g * z,
            ]

        t = np.linspace(0, 80, 9601)
        sol = solve_ivp(
            f, [0, 80], init, t_eval=t, method="DOP853", rtol=1e-11, atol=1e-12
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        return p, t, sol.y.T
    path = ARCHIVE / (name + "-d70-n192")
    beta = float(json.loads(path.with_suffix(".json").read_text())["beta"])
    p = [9, beta, 0, -8 / 7, -5 / 7]
    with np.load(path.with_suffix(".npz")) as file:
        raw = CubicSpline(file["t"], file["xyz"], bc_type="periodic")
        T = file["t"][-1]
    count = int(np.ceil(T * 120))
    t = np.arange(count) * T / count
    return p, t, raw(t + 0.37 * T / count)


def cases():
    ids = sorted(p.name.split("-")[0] for p in ARCHIVE.glob("*-d70-n192.npz"))
    if len(set(ids)) != 34:
        raise ValueError("Expected 34 archived orbits.")
    return ids + list(STARTS)


def score():
    rng = np.random.default_rng(20261212)
    for name in cases():
        actual, t, xyz = sample(name)
        for sigma in [0, 0.001, 0.01]:
            x = xyz[:, 0] + sigma * rng.standard_normal(len(t))
            row = {"case": name, "sigma": sigma, "count": len(t)}
            row.update({"true_" + k: v for k, v in zip(NAMES, actual)})
            try:
                pred, yz, diag = fit(t, x)
            except ValueError as error:
                row.update(status=str(error))
                yield row
                continue
            row.update(status="fit", **pred, **diag)
            y, z = np.sqrt(np.mean((yz - xyz[:, 1:]) ** 2, axis=0)) / np.std(
                xyz[:, 1:], axis=0
            )
            row.update(y_relative_rms=y, z_relative_rms=z)
            yield row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--example",
        choices=cases(),
        help="Write one clean t,x trace instead of benchmark scores",
    )
    a = p.parse_args()
    if a.example:
        _, t, xyz = sample(a.example)
        np.savetxt(
            sys.stdout,
            np.column_stack([t, xyz[:, 0]]),
            delimiter=",",
            header="t,x",
            comments="",
        )
        return
    rows = list(score())
    writer = csv.DictWriter(
        sys.stdout,
        fieldnames=list(dict.fromkeys(k for row in rows for k in row)),
        lineterminator="\n",
    )
    writer.writeheader()
    for row in rows:
        writer.writerow(
            {k: f"{v:.17g}" if isinstance(v, float) else v for k, v in row.items()}
        )


if __name__ == "__main__":
    main()
