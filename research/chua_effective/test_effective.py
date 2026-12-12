"""Replay the exact size bounds and downstream attraction certificate."""

import json
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

from flint import arb as b
from flint import ctx

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
from net import BOX, SECTIONS, determinant, estimate, euler, grid, inverse_bound, passes
from rate import catalog, rate, verify_constants


class CoverTests(unittest.TestCase):
    def test_integer_budget(self):
        for Q, bits in ((1, 0), (4, 3), (2001, 5000)):
            for k in range(5):
                row = estimate(Q, bits, k)
                logH = 14000 * Q
                logr = -40 - 168000 * Q - 4 * bits
                self.assertEqual(row["parameter_radius_exponent_base_2"], logr)
                self.assertEqual(row["dependent_radius_exponent_base_2"], 3 * logr // 4)
                multiplier, exponent = map(
                    int, row["packing_upper_bound"].split(" * 2^")
                )
                self.assertEqual(multiplier, SECTIONS * 5900 * Q * 1648**2)
                self.assertEqual(exponent, 2 * logH - 6 * logr // 4 - k * logr)
                self.assertLess(
                    multiplier.bit_length() + exponent, 10**6 * Q + (6 + 4 * k) * bits
                )
        for args in ((0,), (1, -1), (1, 1, 5)):
            with self.assertRaises(ValueError):
                estimate(*args)

    def test_grid_clipping(self):
        axes = [(F(-1), F(0)), (F(3), F(3))]
        self.assertEqual(list(grid(axes, F(2, 3))), [(F(-2, 3), 3), (F(-1, 6), 3)])

    def test_euler(self):
        p = tuple(lo for lo, _ in BOX)
        # One step at a switch, using the central slope.
        dt = F(1, 100)
        X, M = euler([1, 0, -1], p, dt, 1)
        self.assertEqual(X, (1 - dt * p[2], 0, -1))
        self.assertEqual(M[0], [1 - dt * p[2], dt * p[0], 0])
        self.assertEqual(M[2], [0, -dt * p[1], 1])
        for sign in (-1, 1):
            level = sign * (1 - p[2] / p[3])
            X, M = euler([level, 0, -level], p, dt, 1)
            self.assertEqual(X, (level, 0, -level))
            self.assertEqual(M[0][0], 1 - dt * p[3])

    def test_center_filters(self):
        # Synthetic matrices only. A passing filter is meaningful in a sweep
        # only with a true Euler sample at the prescribed resolution.
        M = [[1, 0, 0], [0, F(1, 2), 0], [0, 0, F(1, 2)]]
        self.assertEqual(determinant(M), F(1, 4))
        self.assertTrue(inverse_bound(M, 2))
        self.assertFalse(inverse_bound(M, 1))
        X, p = (1, 0, -1), tuple(lo for lo, _ in BOX)
        args = (M, 1024, F(1, 10**9), F(1, 8))
        self.assertTrue(passes(X, p, 0, X, *args))
        self.assertFalse(passes(X, p, 1, X, *args))
        self.assertFalse(passes(X, p, 0, [0, 0, 0], *args))
        self.assertFalse(passes(X, p, 0, X, *args[:-1], F(1, 2)))


class RateTests(unittest.TestCase):
    def test_constants(self):
        verify_constants()

    def test_demo(self):
        expected = json.loads(
            (BASE.parents[1] / "results/chua-effective/rate-201.json").read_text()
        )
        self.assertEqual(rate(201, "1/10"), expected)

    def test_inner_tolerance(self):
        rows = catalog()
        with ctx.workdps(320):
            for N in (47, 48, 101, 201):
                for radius in ("0.1", "0.5", "0.99999"):
                    result = rate(N, radius)
                    setting = result["setting"]
                    beta, tol = b(setting["beta"]), b(setting["beta_radius"])
                    self.assertTrue(beta - tol > b(rows[N]["beta_lower"]))
                    self.assertTrue(beta + tol < b(rows[N]["beta_upper"]))
                    self.assertTrue(2 * tol > b("0.98") * b(result["width"]))

    def test_width_only(self):
        self.assertIsNone(rate(47, "1e-12")["setting"])
        for args in ((46,), (47, "1"), (47, "1e-13"), (47, "0")):
            with self.assertRaises(ValueError):
                rate(*args)


if __name__ == "__main__":
    unittest.main()
