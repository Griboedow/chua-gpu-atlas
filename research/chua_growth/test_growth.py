"""Small independent checks. No value of the physical threshold is assumed."""

import unittest
from fractions import Fraction

from growth import bracket, total, windings


class TestGrowth(unittest.TestCase):
    def test_return_count_matches_direct_factorizations(self):
        for C in (2, 3, 10, 31):
            count = 0
            for N in range(1, 501):
                raw = [d for d in range(2, N + 1) if N % d == 0 and N // d >= C * d]
                self.assertEqual(raw, windings(N, C))
                count += len(raw)
                self.assertEqual(total(4 * N, C), count)
                self.assertEqual(total(4 * N + 3, C), count)

    def test_central_divisor_band(self):
        for N in range(2, 400):
            divisors = [d for d in range(1, N + 1) if N % d == 0]
            for C in (2, 3, 4):
                if N < C:
                    continue
                outside = [d for d in divisors if C * d * d <= N or d * d >= C * N]
                self.assertEqual(2 * (1 + len(windings(N, C))), len(outside))

    def test_quadratic_period_by_direct_iteration(self):
        # Check the critical itinerary at both endpoints by rational forward
        # iteration, independently of the square roots used to find them.
        self.assertEqual(bracket(2, 32), (1 << 32, 1 << 32))
        for d in range(3, 12):
            lo, hi = bracket(d, 40)
            self.assertEqual(hi - lo, 1)
            for num, sign in ((lo, -1), (hi, 1)):
                c = Fraction(num, 1 << 40)
                x = -c
                for _ in range(d - 2):
                    x = x * x - c
                    self.assertGreater(x, 0)
                self.assertGreater(sign * (x * x - c), 0)

    def test_precision_and_long_period(self):
        for d in (3, 12, 30, 60, 100):
            lo, hi = bracket(d, 256)
            self.assertEqual(hi, lo + 1)
            self.assertLess(hi, 2 << 256)
            a, b = bracket(d, 60)
            self.assertLessEqual(a << 196, lo)
            self.assertLessEqual(hi, b << 196)

    def test_uniform_bounds(self):
        M, R = 10, 400
        for d in range(2, 81):
            rho = Fraction(1, R ** (2 * d))
            eps = rho * rho
            self.assertLess(M**d * (rho + eps), Fraction(1, 100))
            self.assertLessEqual(d * M ** (d - 1) * (1 + M**d), R**d)
            lip = R**d * (rho + eps)
            self.assertLess(lip, 1)
            self.assertLess(R**d * eps + lip * rho, rho)

    def test_domain(self):
        for fn, a, b in ((windings, 0, 2), (total, 400, 1), (bracket, 1, 32)):
            with self.assertRaises(ValueError):
                fn(a, b)
        with self.assertRaises(TypeError):
            windings(360, 2.5)


if __name__ == "__main__":
    unittest.main()
