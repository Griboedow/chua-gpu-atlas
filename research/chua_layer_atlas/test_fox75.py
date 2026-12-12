"""Small test cases for the two K75 knot calculations."""

import random
import unittest

from flint import fmpz_mat
from fox75 import colouring, minor_determinant
from spherogram import Link


class TestFox(unittest.TestCase):
    def test_torus_knots(self):
        for name in ("T(2,5)", "T(2,15)"):
            knot = Link(name)
            for diagram in (knot, knot.mirror()):
                colors, determinant = colouring(diagram.PD_code())
                self.assertEqual(determinant, len(knot.crossings))
                self.assertGreater(len(set(colors)), 1)
        with self.assertRaisesRegex(AssertionError, "no nonconstant"):
            colouring(Link("T(2,3)").PD_code())

    def test_sparse_cofactor(self):
        rng = random.Random(752)
        for n in range(2, 15):
            rows = [[rng.randrange(-2, 3) for _ in range(n)] for _ in range(n)]
            expected = abs(int(fmpz_mat([r[:-1] for r in rows[:-1]]).det()))
            self.assertEqual(minor_determinant(rows), expected)


if __name__ == "__main__":
    unittest.main()
