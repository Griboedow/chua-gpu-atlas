"""Verify the saddle knot and the twist of its unstable line in a Seifert frame."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import regina

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "research/chua_torus_saddle"))
sys.path.insert(0, str(ROOT / "research/chua_doubled"))

from torus_saddle import b, mat, saddle_center, setup, submatrix

# isort: split

from cables import VIEW, integer_diagram, prepare, projection, twist, vector, writhe
from research.chua_flights.certify_chua_saddle import enclose_saddle
from knots import to_regina


def cycle(digits):
    """Continue an eigenvector through the ten flights of the physical return."""
    f, _, _, beta = setup(digits)
    root = saddle_center(f, beta)
    p, _, _, _ = enclose_saddle(f, root, beta, "1e-55")
    _, J, _, arcs = f.evaluate(list(p.entries()), beta, order=1, verify_path=True)
    M = submatrix(J)
    lam = (M.trace() - (M.trace() ** 2 - 4 * M.det()).sqrt()) / 2
    assert lam < -1 and 0 < M.det() < 1 and not M[0, 1].contains(0)
    # The vector in the section has coordinates (M12, lambda-M11).
    initial = vector([0, M[0, 1], lam - M[0, 0]])
    Y = initial
    variations = []
    pieces = []
    assert len(arcs) == 10
    for i, arc in enumerate(arcs):
        region = arc["region"]
        A, c, _ = f.half.matrices(beta, region)
        duration = arc["duration"]
        start = arc["start"] - c
        # The second half in H^2 is stored after central inversion.
        sign = 1 if i < 5 else -1
        pieces.append((sign * region, A, c * sign, start * sign, duration))
        E = (A * duration).exp()
        U = E * Y
        velocity = A * E * start
        assert not velocity[0, 0].contains(0)
        dt = -U[0, 0] / velocity[0, 0]
        variations.extend([Y[1, 0], Y[2, 0], dt])
        Y = U + velocity * dt
        Y[0, 0] = b(0)
    # Diagnostic. The eigenvector identity proves the negative seam.
    assert all(x.contains(0) for x in (Y - initial * lam).entries())
    return pieces, variations


def order_ratios(digits):
    """Enclose both signed half-return order ratios on the contact interval."""
    f, _, _, beta = setup(digits)
    B = b(beta, "5e-14")
    p, _, _, _ = enclose_saddle(f, saddle_center(f, B), B, "1e-8")
    point = list(p.entries())
    M = submatrix(f.evaluate(point, B, order=2)[1])
    J = submatrix(f.half.evaluate(point, B, order=2)[1])
    a = mat([[b("-.664"), b("-.2")]])
    out = {}
    for name, sign, lo, hi in [
        ("stable", 1, "4.62e-5", "4.63e-5"),
        ("unstable", -1, ".6629", ".6630"),
    ]:
        lam = (M.trace() + sign * (M.trace() ** 2 - 4 * M.det()).sqrt()) / 2
        v = mat([[M[0, 1]], [lam - M[0, 0]]])
        assert not (a * v)[0, 0].contains(0)
        slope = (a * J * v)[0, 0] / (a * v)[0, 0]
        assert b(lo) < slope < b(hi)
        out[name] = [lo, hi]
    return out


def verify(digits=90, samples=128):
    pieces, variations = cycle(digits)
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    L = mat(projection(basis, VIEW)).transpose()
    assert L.det() > 0
    omega, cells = twist(pieces, variations, L)
    crossings, w = writhe(pieces, L, samples)
    vertices = prepare(pieces, 1, samples)[0]
    diagram = integer_diagram(vertices, VIEW)
    assert (len(diagram.crossings), diagram.writhe()) == (crossings, w)
    link = to_regina(diagram)
    assert link.isClassical() and link.countComponents() == 1
    signature = link.sig(False, False, False)
    regina.RandomEngine.reseedWithDefault()
    link.simplify()
    assert link.countComponents() == 1 and link.size() == 0
    assert omega + 2 * w == -1
    return {
        "center": "results/chua-torus-saddle/center.json",
        "beta": json.loads(
            (ROOT / "results/chua-torus-saddle/center.json").read_text()
        )["beta"],
        "decimal_digits": digits,
        "signed_half_order_ratios": order_ratios(digits),
        "samples_per_flight": samples,
        "projection": VIEW,
        "polygon_sha256": hashlib.sha256(
            json.dumps(vertices, separators=(",", ":")).encode()
        ).hexdigest(),
        "signature": signature,
        "crossings": crossings,
        "reduced_crossings": link.size(),
        "knot": "unknot",
        "writhe": w,
        "angle_cells": cells,
        "blackboard_half_turns": omega,
        "zero_linking_half_turns": omega + 2 * w,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the interval proof")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=90)
    parser.add_argument("--samples", type=int, default=128)
    args = parser.parse_args()
    print(json.dumps(verify(args.digits, args.samples), indent=2))
