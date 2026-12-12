"""Regenerate certified integer polygons and compute their Jones polynomials."""

import json
import sys
from pathlib import Path

import regina
from flint import arb as b

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
sys.path.insert(0, str(ROOT / "research/chua_layer_atlas"))
from isotopy import SCALE
from knots import to_regina
from polygon import integer_diagram

if not __debug__:
    raise RuntimeError("Enable assertions for the checks")


def records(file):
    return json.loads((RESULTS / file).read_text())


def subdivide(pieces):
    """Match the optional terminal subdivision in robust.refined_polygon."""
    split = []
    for side, A, c, v, t in pieces:
        if side and t > 3:
            tail = b(6) if t > 6 else b(3)
            prefix = t - tail
            assert prefix > 0
            split.append((side, A, c, v, prefix))
            split.append((side, A, c, (A * prefix).exp() * v, tail))
        else:
            split.append((side, A, c, v, t))
    return split


def vertices(pieces, inv, samples):
    """Repeat the midpoint rounding used by isotopy.prepare."""
    points = []
    for _, A, c, v, t in pieces:
        h = t / samples
        E = (A * h).exp()
        for _ in range(samples):
            points.append(
                tuple(
                    int((x * SCALE).mid().floor().unique_fmpz())
                    for x in (v + c).entries()
                )
            )
            v = E * v
    if inv == -1:
        points.extend([tuple(-x for x in p) for p in points])
    return points


def polynomial(points, sign):
    """Read the selected member in the variable x = sqrt(t)."""
    assert sign in (-1, 1)
    for view in (3, 1, 2, 0):
        try:
            link = integer_diagram(points, view)
        except ValueError:
            continue
        if sign == -1 and link.crossings:
            link = link.mirror()
        G = to_regina(link)
        assert G.countComponents() == 1 and G.isClassical()
        regina.RandomEngine.reseedWithDefault()
        G.simplify()
        if G.size() > 80:
            continue
        polynomial = G.jones()
        coeff = [
            [i, int(str(polynomial[i]))]
            for i in range(polynomial.minExp(), polynomial.maxExp() + 1)
            if str(polynomial[i]) != "0"
        ]
        assert sum(c for i, c in coeff) == 1
        return coeff, view
    raise ArithmeticError("No suitable projection")
