"""Independent checks for strip orders, inversions and invariant calculations."""

import json
import unittest

import regina
import spherogram
from mode_diagrams import (
    ROOT,
    b,
    boundary,
    clock,
    ctx,
    invariants,
    jones_sweep,
    peak,
    planar_diagram,
    reduced_minor,
)


class ModeTests(unittest.TestCase):
    def archived(self, name):
        path = ROOT / "results/chua-peak-knots/diagrams.json"
        knot = regina.Link.fromSig(json.loads(path.read_text())[name]["signature"])
        regina.RandomEngine.reseedWithDefault()
        knot.simplify()
        return knot

    def test_k9_complement(self):
        knot = self.archived("K9")
        poly = knot.alexander()
        self.assertEqual(poly.degree(), 10)
        self.assertEqual(
            [(-1)**i * int(str(poly[i])) for i in range(11)],
            [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1],
        )
        exterior = knot.complement()
        self.assertEqual(exterior.isoSig(), "dLQacccjnbs")
        # Check the integer equations, ignoring SnapPea's numerical solution.
        ideal = regina.SnapPeaTriangulation(exterior)
        self.assertEqual(ideal.isoSig(), exterior.isoSig())
        self.assertEqual(ideal.countCompleteCusps(), 1)
        self.assertEqual(ideal.countEdges(), 3)
        eq = ideal.gluingEquationsRect()
        self.assertEqual((eq.rows(), eq.columns()), (5, 7))
        self.assertEqual(
            [[int(str(eq.entry(i, j))) for j in range(7)] for i in range(5)],
            [
                [1, 1, 2, -1, -1, 0, 1],
                [-1, -1, -2, 0, 0, 1, 1],
                [0, 0, 0, 1, 1, -1, 1],
                [0, 0, 0, -2, 0, 1, 1],
                [1, -1, 0, -2, 0, 1, 1],
            ],
        )
        pd = spherogram.Link("12n242").PD_code()
        pretzel = regina.Link.fromPD([[i + 1 for i in row] for row in pd])
        regina.RandomEngine.reseedWithDefault()
        self.assertEqual(pretzel.complement().isoSig(), exterior.isoSig())
        self.assertNotEqual(pretzel.jones(), knot.jones())
        pretzel.reflect()
        self.assertEqual(pretzel.jones(), knot.jones())

    def test_k21_nonfibered(self):
        poly = self.archived("K21").alexander()
        self.assertEqual(poly.degree(), 20)
        self.assertEqual(
            [int(str(poly[i])) for i in range(21)],
            [2, -4, 2, 0, 2, -1, -4, 3, 2, 3, -9, 3, 2, 3, -4, -1, 2, 0, 2, -4, 2],
        )

    def test_strict_boundary_orders(self):
        with ctx.workdps(100):
            low = b(1)
            high = low + b("1e-70")
            self.assertEqual(boundary([(0, high, -1), (0, low, 1)]), [1, -1])
            with self.assertRaises(AssertionError):
                boundary([(0, low, -1), (0, low, 1)])

    def test_different_cuts_and_mirrors(self):
        source = ROOT / "results/chua-peak-search/peaks.jsonl"
        table = {r["K"]: r for r in map(json.loads, source.read_text().splitlines())}
        for k, target in [(3, (1, 1, 0)), (8, (5, 11, -30)), (11, (25, 121, 0))]:
            flights, beta = peak(table[k])
            mirror = [(-r, A, -c, -X, t) for r, A, c, X, t in flights]
            for f, m in [(flights, 1), (mirror, -1)]:
                for denom in (3, 5):
                    with self.subTest(k=k, mirror=m, phase_denom=denom):
                        code = clock(f, beta, b(1) / denom)
                        code = json.loads(json.dumps(code))
                        pd = planar_diagram(code)
                        actual = (
                            reduced_minor(code, -1),
                            reduced_minor(code, 2),
                            jones_sweep(pd),
                        )
                        self.assertEqual(actual, invariants(pd))
                        self.assertEqual(actual, (target[0], target[1], m * target[2]))


if __name__ == "__main__":
    unittest.main()
