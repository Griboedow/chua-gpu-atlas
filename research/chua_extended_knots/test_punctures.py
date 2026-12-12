"""Small independent checks on the direction and line-exclusion tests."""

import unittest

from flint import arb as b
from flint import arb_mat as mat
from punctures import SCALE, TICKS, avoids, endpoints, outward

S = SCALE
SQUARE = [(S, S, 0), (2 * S, S, 0), (2 * S, -S, 0), (S, -S, 0)]


class PunctureTests(unittest.TestCase):
    def test_inverse_member(self):
        self.assertEqual(outward(SQUARE, 1), "R")
        self.assertEqual(outward(SQUARE, -1), "L")

    def test_direction(self):
        with self.assertRaisesRegex(AssertionError, "reversed passage"):
            outward(SQUARE[::-1], 1)

    def test_puncture(self):
        with self.assertRaisesRegex(AssertionError, "edge hits puncture"):
            outward([(S, S, 0), (2 * S, -S, 0)], 1)

    def test_partial_edge(self):
        partial = endpoints(SQUARE, TICKS // 2, 3 * TICKS // 4)
        self.assertEqual(partial[0], (3 * S // 2, S, 0))
        self.assertEqual(partial[1], (7 * S // 4, S, 0))

    def test_interpolation(self):
        # The constant orbit x=1 and polygon x=2 each avoid x=3/2, y=0,
        # but their interpolation hits it. A common half-space is essential.
        arc = (1, mat(3, 3), mat([[1], [0], [0]]), mat(3, 1), b(1))
        self.assertGreater(avoids([(S, 0, 0)] * 4, [arc], 4, 1), 0)
        with self.assertRaisesRegex(AssertionError, "unresolved line avoidance"):
            avoids([(2 * S, 0, 0)] * 4, [arc], 4, 1)


if __name__ == "__main__":
    unittest.main()
