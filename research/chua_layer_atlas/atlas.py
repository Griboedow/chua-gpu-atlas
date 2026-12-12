"""Generate predictions and check each of the independent claims."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from forecast import predict
from validate import normalized, patch
from window import BASE, unpack, window


def waveform(row, samples=512):
    """Samples in equal time increments on [0,T), including the inverted half."""
    D, x = unpack(row)
    D.params = tuple(np.array(BASE) + np.array(row.get("offsets", [0] * 3), float))
    ts = x[D.z + 2]
    A, _, _, c = D.mats(x[-1], ts)
    start = np.asarray(row["states"], float)
    breaks = np.r_[0, np.cumsum(ts)]
    end = breaks[-1]
    result = []
    for u in np.linspace(0, end * (2 if D.inv == -1 else 1), samples, endpoint=False):
        t = u if u < end else u - end
        i = np.searchsorted(breaks, t, side="right") - 1
        Y = c[i] + expm(A[i] * (t - breaks[i])) @ (start[i] - c[i])
        result.append([u, *(Y if u < end else -Y)])
    return result


def check(row, flags):
    direction = row.get("offsets", [0, 0, 0])
    out = {
        "id": row["id"],
        "inv": row["inv"],
        "beta": row["beta"],
        "offsets": direction,
        "motion": "both"
        if row["inv"] == -1 or len(set(row["regions"][::2])) > 1
        else "single",
    }
    if "wave" in flags:
        out["wave"] = waveform(row)
    if "fixed" in flags:
        proof = patch(row, direction)
        out["fixed"] = {
            k: proof[k]
            for k in (
                "full_period",
                "parameter_radius",
                "box_radius",
                "krawczyk_ratio_upper",
                "full_period_x_maxima",
                "upward_returns",
                "trace_signed",
                "determinant_signed",
            )
        }
    if "marker" in flags:
        m = out["marker"] = normalized(row, direction)
        if "fixed" in flags:
            assert m["peaks"] == proof["full_period_x_maxima"]
            assert m["returns"] == proof["upward_returns"]
    if "window" in flags or "edges" in flags:
        if "params" in row:
            raise ValueError("use base seeds and --direction to continue the window")
        w = out["window"] = window(
            row, np.array(BASE) + np.array(direction, float), roots="edges" in flags
        )
        if "edges" in flags:
            for k in ("lower", "upper"):
                edge = w[k]
                if not edge["mark"]:
                    raise ValueError("complex crossing, no real multiplier equation")
                v = normalized(edge.pop("root"), direction)
                edge.update(enclosure=v["beta"], ratio_upper=v["ratio_upper"])
    return out


def evaluate(row, mode, direction, flags):
    if mode == "forecast":
        out = predict(row, direction)
        out["offsets"] = direction[:3]
        return out
    if mode == "window":
        if "params" in row or "offsets" in row:
            raise ValueError("window continuation requires the original base rows")
        row = dict(row, offsets=direction)
        return check(row, flags)
    return check(row, flags)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["forecast", "check", "window"])
    parser.add_argument("input", type=Path)
    parser.add_argument("--id", nargs="+")
    parser.add_argument(
        "--direction",
        nargs="+",
        default=["0", "0", "0"],
        help="Offsets da dm0 dm1 [dbeta] from the rational base",
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--fields", nargs="+", choices=["wave", "marker", "fixed", "window", "edges"]
    )
    a = parser.parse_args()
    if len(a.direction) != 3 and not (a.mode == "forecast" and len(a.direction) == 4):
        parser.error("expected 3 offsets or 4 in fixed-beta forecast mode")
    rows = json.loads(a.input.read_text())
    if a.id:
        rows = [r for r in rows if r["id"] in a.id]
        if set(a.id) - {r["id"] for r in rows}:
            parser.error("missing id")
    if not rows:
        parser.error("empty input")
    flags = a.fields or (["window", "edges"] if a.mode == "window" else ["fixed"])
    if a.mode == "window" and not set(flags) <= {"window", "edges"}:
        parser.error("use check on forecast rows for waveform and orbit checks")
    if a.mode == "check" and a.direction != ["0", "0", "0"]:
        parser.error("check reads exact offsets from each seed")
    if a.mode == "forecast" and any("params" in r or "offsets" in r for r in rows):
        parser.error("this CLI forecasts from the rational base")
    fn = partial(evaluate, mode=a.mode, direction=a.direction, flags=flags)
    with ProcessPoolExecutor(a.jobs) as pool:
        result = list(pool.map(fn, rows))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
