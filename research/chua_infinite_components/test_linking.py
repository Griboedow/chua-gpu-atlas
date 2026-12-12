"""Small tests of the guards and orientations used in the component proof."""

import json
import unittest

from escape import axes, boxes, check
from flint import arb as b
from flint import ctx
from verify import RESULTS, SCALE, constants, disjoint_link, finalize


def polygon(vertices):
    return finalize([([SCALE * t for t in p], list(map(b, p))) for p in vertices])


class Linking(unittest.TestCase):
    def test_signed_hopf_link(self):
        outer = polygon([(-2, -2, 0), (2, -2, 0), (2, 2, 0), (-2, 2, 0)])
        through = [(0, 0, 1), (3, 0, 1), (3, 0, -1), (0, 0, -1)]
        self.assertEqual(disjoint_link(outer, polygon(through))[0], 1)
        self.assertEqual(disjoint_link(polygon(through), outer)[0], 1)
        self.assertEqual(disjoint_link(outer, polygon(through[::-1]))[0], -1)

    def test_contact_and_vertex_rejected(self):
        outer = polygon([(-2, -2, 0), (2, -2, 0), (2, 2, 0), (-2, 2, 0)])
        for corner in [(2, 0, -1), (3, 0, 0)]:
            through = polygon([(0, 0, 1), (3, 0, 1), corner, (0, 0, 0)])
            with self.assertRaises(AssertionError):
                disjoint_link(outer, through)

    def test_separatrix_guards(self):
        with ctx.workdps(80):
            cell = next(boxes((2, 30, 4, 2)))
            _, ell, rho, seed, tip = axes(*cell)
            self.assertTrue(seed[0].contains(1))
            self.assertGreater(sum(x * y for x, y in zip(ell, tip)) - rho, b("0.95"))
            self.assertTrue(check(*cell)[0])
            self.assertFalse(check(*next(boxes((1, 1, 1, 1))))[0])

    def test_constants(self):
        with ctx.workdps(80):
            replay = json.loads(
                (RESULTS / "chua-infinite-components/certificate.json").read_text()
            )
            self.assertEqual(constants(), replay["constants"])


if __name__ == "__main__":
    unittest.main()
