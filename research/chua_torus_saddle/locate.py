"""Reproduce the two tangent-line seed values to forty digits."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.chua_flights.certify_chua_saddle import enclose_saddle
from research.chua_flights.chua_interval_connection import connect
from torus_saddle import (
    BASE,
    EXCURSION,
    TorusMap,
    b,
    col,
    mat,
    midpoint,
    saddle_center,
    submatrix,
)


def unit(v):
    return v / (sum(x * x for x in v.entries())).sqrt()


def approximate():
    f = TorusMap(125)
    beta = b("14.3079155717064312484")
    p = saddle_center(f, beta)
    D = submatrix(f.evaluate(list(p.entries()), beta)[1])
    tr = D[0, 0] + D[1, 1]
    m = ((tr**2 - 4 * D.det()).sqrt() - tr) / 2
    cols = [unit(col([-D[0, 1], D[0, 0] + ev])) for ev in (m, D.det() / m)]
    coordinates = [
        [e[i, 0].mid().str(24, radius=False) for e in cols] for i in range(2)
    ]
    V = mat([[b(x) for x in r] for r in coordinates])
    W = V.inv()
    a = b("5.14635380e-8")
    for _ in range(5):
        p = saddle_center(f, beta)
        p, pb, pbb, _ = enclose_saddle(f, p, beta, "1e-93", inflation_floor="1e-103")
        g, J, H, _ = connect(f, a, b(0), beta, beta, p, pb, pb, pbb, V, W, EXCURSION)
        R = col([g[0, 0], J[0, 0]])
        S = mat([[J[0, 0], J[0, 2]], [H[0][0, 0], H[0][0, 2]]])
        step = midpoint(S.inv() * R)
        a, beta = (a - step[0, 0]).mid(), (beta - step[1, 0]).mid()
    return a, beta, coordinates


if __name__ == "__main__":
    a, beta, coords = approximate()
    src = json.loads((BASE / "center.json").read_text())
    if not (
        src["coordinates"] == coords
        and abs(a - b(src["a"])) < b("1e-40")
        and abs(beta - b(src["beta"])) < b("1e-40")
    ):
        raise ArithmeticError("Numerical seed changed")
    print("Tangent-line seed recovered to absolute error below 1e-40.")
