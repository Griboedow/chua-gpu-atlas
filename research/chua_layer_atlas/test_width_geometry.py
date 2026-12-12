"""Regression checks for the interval widths and the two local exponents."""

import json
import unittest
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from width_arc import SEED, FlightChart, coverage
from width_connect import reference
from width_onset import onset

RESULTS = Path(__file__).resolve().parents[2] / "results/chua-global-width"


class TestWidthGeometry(unittest.TestCase):
    def test_multiple_coverage(self):
        with ctx.workdps(40):
            windows = [(b(0), b(4)), (b(1), b(6)), (b(3), b(5)), (b(9), b(10))]
            z = coverage(windows)
            for key, value in [("sum_width", 12), ("union", 7), ("at_least_two", 4)]:
                self.assertTrue(b(z[key]).contains(value))
            with self.assertRaises(ArithmeticError):
                coverage([(b(0), b(1)), (b(1), b(2))])

    def test_fold_and_modal_tangent(self):
        with ctx.workdps(65):
            ch = FlightChart(b(".724"))
            p = ch.refine(SEED, b("3.04"))[0]
            x, X, pair, edge, _, cnt, _ = ch.cell(p, b("3.05873"), b("3.05874"))
            self.assertEqual(edge, 1)
            self.assertEqual((cnt["peaks"], cnt["returns"]), (11, 3))
            z = ch.enclose(x, m=edge)
            self.assertTrue(all(v.contains_interior(w) for v, w in zip(X, z)))
            self.assertTrue(b("14.44255866538248965", "1e-17").contains(z[-1]))
            # Check the cofactor law for raw and modal equations away from the fold.
            _, J, _ = ch.endpoint(pair[0], 1)
            n = ch.n
            raw = mat(n, n, [J[i, j] for i in range(n) for j in range(n)])
            for j in range(n + 1):
                J[n, j] = int(j == ch.k)
            _, H, _ = ch.modal(pair[0], b("3.05873"))
            cofactor = raw.det() / J.det()
            self.assertTrue(cofactor < 0)
            self.assertTrue(cofactor.overlaps(H.solve(ch.unit)[n, 0]))

    def test_results(self):
        with ctx.workdps(55):
            rows = json.loads((RESULTS / "arcs.json").read_text())
            self.assertEqual([len(r["windows"]) for r in rows], [1, 2, 3, 3])
            self.assertEqual(sum(r["cells"] for r in rows), 866)
            for row in rows:
                for w in row["windows"]:
                    lo = b(w["interior"]["lower"])
                    hi = b(w["interior"]["upper"])
                    self.assertTrue(lo < b(w["width"]) < hi)
                    self.assertTrue(hi / lo < b("1.000553"))
            self.assertEqual(rows[1]["windows"][0]["endpoints"], [1, 1])
            for w in rows[1]["windows"]:
                self.assertTrue(b(w["lower"]) < b("14.4425596") < b(w["upper"]))
            self.assertTrue(b(rows[1]["coverage"]["at_least_two"]) > b("1.92821e-6"))
            self.assertEqual(
                reference(),
                json.loads((RESULTS / "connections.json").read_text())["reference"],
            )

    def test_onsets(self):
        with ctx.workdps(90):
            for m, a, t, power, coeff in [
                (1, ".72136", "3.062", "3/2", "0.01416927195099"),
                (-1, ".72677", "3.02", "1/2", "0.00397173565545"),
            ]:
                r = onset(m, a, t)
                self.assertEqual(r["exponent"], power)
                self.assertTrue(abs(b(r["coefficient"]) - b(coeff)) < b("5e-15"))
                for z in r["checks"]:
                    self.assertTrue(b(z["relative_error"]) < 4 * b(z["step"]))


if __name__ == "__main__":
    unittest.main()
