"""Section and first two jets for the asymmetric saddle of P = H squared."""

import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.chua_flights.certify_chua_saddle import submatrix
from research.chua_flights.chua_interval_map import IntervalHalfMap, col, eye, midpoint

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/chua-torus-saddle"
PARENT = ("0.23587562", "-0.44458585")
EXCURSION = 22


class TorusMap:
    """Upward first return, in coordinates y,z at x=0 near PARENT."""

    moving_frame = True

    def __init__(self, digits):
        self.half = IntervalHalfMap(digits)

    def evaluate(self, point, beta, order=2, verify_path=False, centered=True):
        first, A, B, arcs = self.half.evaluate(
            point, beta, order, verify_path, centered
        )
        second, C, D, tail = self.half.evaluate(
            list(first.entries()), beta, order, verify_path, centered
        )
        jac = hess = None
        if order:
            T = mat([[A[i, j] for j in range(3)] for i in range(2)] + [[0, 0, 1]])
            jac = C * T
            if order > 1:
                hess = [
                    T.transpose() * D[i] * T + B[0] * C[i, 0] + B[1] * C[i, 1]
                    for i in range(2)
                ]
        return second, jac, hess, arcs + tail


def saddle_center(f, beta, guess=PARENT):
    """Newton seed. The proof subsequently applies interval contraction."""
    p = col([b(x) for x in guess])
    beta = beta.mid()
    for _ in range(max(8, ctx.dps.bit_length() + 1)):
        value, J, _, _ = f.evaluate(list(p.entries()), beta, order=1)
        residual = value - p
        if all(abs(x) < b(10) ** (-(ctx.dps - 27)) for x in residual.entries()):
            return p
        p = midpoint(p - (submatrix(J) - eye(2)).inv() * residual)
    raise ArithmeticError("Saddle seed failed")


def setup(digits=96):
    import json

    f = TorusMap(digits)
    src = json.loads((BASE / "center.json").read_text())
    assert src["iterations"] == EXCURSION
    V = mat([[b(x) for x in r] for r in src["coordinates"]])
    return f, V, b(src["a"]), b(src["beta"])


def samples(digits=96, beta_shift="0"):
    """The local chart followed by positions 0 through 21 of the excursion."""
    from research.chua_flights.certify_chua_saddle import enclose_saddle
    from research.chua_flights.chua_interval_connection import connect

    f, V, a, beta = setup(digits)
    beta += b(beta_shift)
    W = V.inv()
    B = b(beta, "5e-14")
    center = saddle_center(f, beta)
    p0, pb0, pbb0, _ = enclose_saddle(f, center, beta, "1e-58")
    pB, pb, pbb, _ = enclose_saddle(f, center, B, "1e-8")
    *_, refs = connect(f, a, b(0), beta, beta, p0, pb0, pb0, pbb0, V, W, EXCURSION)
    A, S = b(a, "1e-14"), b(0, "6e-11")
    *_, rec = connect(
        f, A, S, B, beta, p0, pb0, pb, pbb, V, W, EXCURSION, refs, verify_path=True
    )
    square = pB + V * col([b(0, "7e-8")] * 2)
    assert all(abs(z) < b("7e-8") for z in (W * (rec[-1]["state"] - pB)).entries())
    points = [square, pB + V * col([A, S])] + [r["state"] for r in rec[:-1]]
    return f, B, pB, points
