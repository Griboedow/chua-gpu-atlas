"""Small positive and negative checks for the orbit-to-polygon certificate."""

import sys
import unittest
from pathlib import Path

from flint import arb, arb_mat, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from isotopy import certify_polygon, prepare, prove, vector
from lift import solve

from validate import normalized


class TestIsotopy(unittest.TestCase):
    def test_circle_and_repeated_cover(self):
        with ctx.workdps(125):
            A = arb_mat([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
            c, v = vector((0, 0, 0)), vector((1, 0, 0))
            one = [(0, A, c, v, 2 * arb.pi())]
            _, cells = prepare(one, 1, 128)
            self.assertEqual(sum(prove(cells, one).values()), 128 * 127 // 2)
            # Each turn is locally embedded. The second covers the first.
            twice = [(0, A, c, v, 4 * arb.pi())]
            _, cells = prepare(twice, 1, 128)
            with self.assertRaisesRegex(ValueError, "unresolved pair"):
                prove(cells, twice)
            with self.assertRaisesRegex(ValueError, "unresolved pair"):
                prove(cells, twice, physical_cones=True)

    def test_symmetric_marker(self):
        row = solve("CRL", "S08")
        witness = []
        normalized(row, witness=witness)
        with self.assertRaisesRegex(ValueError, "unresolved"):
            certify_polygon(row, 4, witness=witness)
        polygon, summary = certify_polygon(row, witness=witness)
        n = len(polygon)
        self.assertEqual(sum(summary["pairs"].values()), n * (n - 1) // 2)
        self.assertEqual(summary["pairs"]["adjacent"], n)
        self.assertEqual(
            polygon[n // 2 :], [tuple(-x for x in p) for p in polygon[: n // 2]]
        )

    def test_direct_closure(self):
        row = solve("CR", "S08")
        self.assertEqual(row["inv"], 1)
        polygon, summary = certify_polygon(row)
        self.assertEqual(summary["peaks"], 5)
        self.assertEqual(len(polygon), len(row["t"]) * summary["samples"])


if __name__ == "__main__":
    unittest.main()
