"""Section and extremum enclosures over the homoclinic connection."""

import json
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from research.chua_flights.certify_chua_saddle import enclose_saddle, saddle_center
from research.chua_flights.chua_interval_connection import connect
from research.chua_flights.chua_interval_map import IntervalHalfMap, col


def samples(digits):
    root = Path(__file__).resolve().parents[2] / "results/chua-layer-infinity"
    conf = json.loads((root / "connection-center.json").read_text())
    assert conf["iterations"] == 27
    f = IntervalHalfMap(digits)
    V = mat(
        [
            [b(x) for x in r]
            for r in json.loads((root / "local-certificate.json").read_text())[
                "coordinates"
            ]
        ]
    )
    a, b0 = b(conf["a"]), b(conf["beta"])
    B = b(b0, "5e-14")
    p = saddle_center(f, b0)
    p0, pb0, pbb0, _ = enclose_saddle(f, p, b0, "1e-55")
    pB, pb, pbb, _ = enclose_saddle(f, p, B, "1e-8")
    _, _, _, refs = connect(f, a, b(0), b0, b0, p0, pb0, pb0, pbb0, V, V.inv(), 27)
    _, _, _, rec = connect(
        f,
        b(a, "1e-14"),
        b(0, "8e-11"),
        B,
        b0,
        p0,
        pb0,
        pb,
        pbb,
        V,
        V.inv(),
        27,
        refs,
        verify_path=True,
    )
    assert abs(rec[-1]["state"][0, 0] - pB[0, 0]) < b("1e-10") and abs(
        rec[-1]["state"][1, 0] - pB[1, 0]
    ) < b("1e-10")
    points = [pB + V * col([b(0, "1e-7"), b(0, "1e-7")])] + [r["state"] for r in rec]
    return f, B, pB, points


def extrema(A, X, dt, n):
    h = dt / n
    unit = (A * h * b("0.5", "0.5")).exp()
    last = (A * X)[0, 0]
    assert not last.contains(0)
    collar = None
    count = 0
    for i in range(n):
        v = unit * ((A * (h * i)).exp() * X)
        speed = (A * v)[0, 0]
        if speed.contains(0):
            curvature = (A * A * v)[0, 0]
            if curvature.contains(0):
                raise ValueError(f"No curvature sign {i}/{n}")
            sign = curvature > 0
            if collar is not None and sign != collar:
                raise ValueError("curvature")
            collar = sign
            continue
        count += int((last > 0) != (speed > 0))
        collar = None
        last = speed
    end = (A * ((A * dt).exp() * X))[0, 0]
    assert not end.contains(0)
    return count + int((last > 0) != (end > 0))
