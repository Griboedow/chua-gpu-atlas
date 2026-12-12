"""Small regression and independent derivative checks for the disk proof."""

import unittest

from disk import (
    LIMITS,
    IntervalHalfMap,
    b,
    box,
    cell,
    check_paths,
    col,
    coords,
    core,
    mat,
    midpoint,
    vary_beta,
)


class TwistDiskTests(unittest.TestCase):
    def setUp(self):
        self.flow = IntervalHalfMap(50)

    def test_derivative(self):
        """Independent event-by-event calculation at a point in each test cell."""
        R, V = coords()
        for i in [0, 233, 511]:
            a, d, beta = cell(LIMITS, (512, 1, 1), (i, 0, 0))
            x = col([a, d])
            tw, arcs = box(self.flow, x, beta)
            self.assertTrue(tw < b("-.12"))
            check_paths(self.flow, beta, arcs, {})
            _, J, _, _ = self.flow.evaluate(
                list((V * midpoint(x)).entries()), beta.mid(), order=1, verify_path=True
            )
            at_center = (R * mat([[J[i, j] for j in range(2)] for i in range(2)]) * V)[
                0, 1
            ]
            self.assertTrue(tw.contains(at_center))

    def test_beta_envelope(self):
        beta = b("14.32", ".0005")
        t = b("1.52")
        for r in (0, 1):
            _E, _F, boxE, boxF = vary_beta(self.flow, beta, r, t)
            for x in ("14.3195", "14.3205"):
                A, _, G = self.flow.matrices(b(x), r)
                u, v, _ = self.flow.exponential_derivatives(A, G, t, 1)
                for large, small in [(boxE, u), (boxF, v)]:
                    self.assertTrue(
                        all(
                            b1.contains(b2)
                            for b1, b2 in zip(
                                large.entries(), small.entries(), strict=True
                            )
                        )
                    )

    def test_core_marker(self):
        p = core()
        self.assertTrue(b("14.3299") < p[2, 0] < b("14.33"))

    def test_invalid_flight(self):
        a, d, beta = cell(LIMITS, (512, 1, 1), (8, 0, 0))
        _, arcs = box(self.flow, col([a, d]), beta)
        start, t, end = arcs[0]
        arcs[0] = (start, t + 1, end)
        with self.assertRaises(AssertionError):
            check_paths(self.flow, beta, arcs, {})


if __name__ == "__main__":
    unittest.main()
