"""Exact arithmetic checks for the constants in FOLD.md, GAPS.md and UPPER.md.

These tests start from the stated analytic estimates, including the small
remainder hypothesis on the block map. They neither compute a physical
threshold n nor validate that hypothesis for a numerical return. The
implicit function, topology and Pfaffian arguments are in the proofs.
"""

import unittest
from fractions import Fraction as F


def dyadic(bits):
    return F(1, 2**bits)


EPS = dyadic(128)
G_MIN = 300
D_MIN = G_MIN + 3
RATIO = F("1.99")
STATE_ERROR = dyadic(26)


class TestFold(unittest.TestCase):
    def test_tail_and_linear_solve(self):
        # Undo the three positive square roots defining u, in reverse order.
        upper = F("1.962")
        value = upper
        for _ in range(3):
            self.assertGreater(value, 0)
            value = value**2 - 2
        self.assertGreater(value, 0)
        self.assertGreater(2 - upper, F("0.19")**2)
        self.assertGreater(4 - upper**2, F(2, 8)**2)

        radius = dyadic(20)
        contraction = 16 * (2 * radius + 2 * EPS)
        residual = dyadic(32) + dyadic(42) + EPS
        self.assertLess(16 * residual + contraction * radius, radius)
        self.assertLess(16 / (1 - contraction), 17)
        self.assertLess(17 * residual, STATE_ERROR)
        self.assertLess(2 * STATE_ERROR + 2 * EPS, dyadic(24))
        self.assertGreater(2 * (1 - dyadic(24) / F("0.38")), RATIO)
        self.assertGreater(F("0.19") - STATE_ERROR, F("0.18"))

    def test_parameter_derivative(self):
        # First 16 terms of -sum 1/D_{1,k} are positive. Bound the rest
        # by a geometric series and allow for the perturbed linear solve.
        error = 8 * dyadic(G_MIN - 16)
        low = sum(F(1, 4**k) for k in range(1, 17))
        high = sum((4 - error)**(-k) for k in range(1, 17))
        loss = 8 * dyadic(16) + 17 * (16 * dyadic(24) + EPS)
        loss += EPS + (1 + EPS) * 60 * EPS
        self.assertGreater(low - 1 - loss, F("-0.68"))
        self.assertLess(high - 1 + loss, F("-0.65"))

    def test_second_derivatives(self):
        self.assertLess(17 * (1 + EPS), 18)
        curvature = 2 * 18**2 + 9 * EPS * 18**2
        self.assertLess(17 * curvature, 2**15)
        self.assertLess(3 * 18, 60)
        self.assertLess(3 * 2**15 + 9 * 18**2, 2**17)
        self.assertLess(2**15 + (1 + EPS) * 2**15 + curvature, 2**17)

        # The inverse subproducts sum to at most 8/(1.99-1). The bound
        # for the second half starts after floor(d/2) >= 151 terms.
        weight = 8 / (RATIO - 1)
        self.assertLess(weight * (1 + EPS) * 60, 2**10)
        first = 8 / RATIO**(D_MIN - 1) + 2**10 * EPS
        self.assertLess(first + (1 + EPS) * 60 * EPS + EPS, dyadic(100))
        second_error = (1 + EPS) * 2**17 + 9 * 18**2
        self.assertLess(second_error, 2**19)
        decay = RATIO**(-(D_MIN // 2))
        early = 8 * decay + 2**10 * EPS
        second = weight * (2 * early**2 + 2**19 * EPS)
        second += weight * decay * (2 * 18**2 + 2**19 * EPS)
        self.assertLess(second + second_error * EPS, dyadic(80))

    def test_fold_and_determinant(self):
        # The residual at a=-2 stays inside the change available on
        # either side in a. Then differentiate R(t,a(t))=0 twice.
        self.assertLess(2 * 17 + 1, 40)
        residual = 4 * dyadic(G_MIN) + 40 * EPS + dyadic(64) + dyadic(132)
        self.assertLess(residual, F("0.65") * dyadic(42))
        slope = dyadic(29)
        self.assertLess((2 * dyadic(32) + dyadic(100)) / F("0.65"), slope)
        loss = dyadic(80) + 2**17 * (2 * slope + slope**2)
        self.assertGreater((2 - loss) / F("0.68"), F("2.8"))
        self.assertLess((2 + loss) / F("0.65"), F("3.2"))

        self.assertLess((6 + EPS) * EPS + (1 + EPS) * EPS, 8 * EPS)
        self.assertGreater(1 - 8 * EPS, F(1, 2))
        self.assertGreater(2 * (1 - dyadic(20))**2, RATIO)
        self.assertLess(2 * (1 + dyadic(20))**2, F("2.01"))
        self.assertEqual((F(3, 2)**2 - F(1, 2)**2) / 2**2, F(1, 2))


class TestWindowGaps(unittest.TestCase):
    def test_terminal_run(self):
        # If u_next <= 6*v_next then u <= 6*v. The minimum of 5T-d
        # occurs at the largest padding, 71, for fixed M and G.
        self.assertGreater(2 * F("0.18") - EPS, F("0.35"))
        self.assertLess(1 + EPS, F("1.01"))
        self.assertLess(F("1.01") + 6 * EPS, 6 * (F("0.35") - 6 * EPS))
        self.assertLess(7 * EPS, dyadic(100))
        self.assertGreater(2 * G_MIN + 2 - 71, 0)
        self.assertGreater(2 * (F("0.19") - STATE_ERROR), F("0.36"))

    def test_common_prefix(self):
        # The angle contracts 16 times. Use pi < 4 and |(2 cos)'| <= 2.
        self.assertLess(8 * dyadic(16) + STATE_ERROR, F("0.01"))
        self.assertGreater(2 * F("0.99") - EPS, F("1.97"))
        ratio = F("1.9") / F("1.97")
        # Eliminate V <= (1 + eps*U)/(1-eps) from the inequality for U.
        self.assertGreater((1 - ratio) * (1 - EPS) - EPS, 0)
        self.assertLess(4 / F("1.9")**(G_MIN // 5), dyadic(32))
        stencil = (-25, 48, -36, 16, -3)
        for k in range(5):
            moment = sum(coef * j**k for j, coef in enumerate(stencil))
            self.assertEqual(moment, 12 if k == 1 else 0)

    def test_separation_rates(self):
        # Weighted row sums in max(|X|,32|Y|).
        correction = EPS + (1 + EPS) / 32
        self.assertLess(2 * (2 + STATE_ERROR) + correction, 5)
        self.assertLess(2 * F("1.01") + correction, F("2.1"))
        self.assertLess(33 * EPS, F("2.1"))
        # Raise to common integer powers to avoid all fractional powers.
        self.assertLess(F("2.1")**8 * 5, F("2.8")**8)
        self.assertLess(F("2.1")**40 * 5**5, F("1.9")**64)
        self.assertLess(F("2.8"), RATIO**2)


class TestUpperBounds(unittest.TestCase):
    def test_angle_budgets(self):
        # Bound omega^2 in both regions using the certified real roots.
        for h, eta in (("1.30", "2.16"), ("2.58", "3.9")):
            self.assertLess(F(h) * F("14.7") / F(eta), 10)
        self.assertLess(4 * 5 * 59, 2 * 600)
        # Even number of terms in 4*arctan(1) gives a lower bound for pi.
        pi_lower = 4 * sum(F((-1)**i, 2 * i + 1) for i in range(32))
        self.assertLess(4 * 59, 76 * pi_lower)

    def test_pfaffian_budgets(self):
        # At most 2Q flights, four witnesses. Check the coefficient of
        # each and the constant separately in the variable budget.
        fixed = 4 + 6 + 1 + 15
        per_flight = 4 + 1 + 5
        per_witness = 1 + 1 + 3
        self.assertLessEqual(fixed + 4 * per_witness, 46)
        self.assertLessEqual(2 * per_flight, 20)
        self.assertLessEqual(1 + 3 * 4, 13)
        self.assertLessEqual(3 * 2, 6)
        self.assertLessEqual(sum(F(1, 4**i) for i in range(5)), 2)

        # Divide the degree bound by Q^2. The resulting terms decrease
        # or stay fixed for Q >= 1, so it suffices to set Q=1.
        degree = 9 * 2 * (2 * 600 + 8) + 9 * 2 + 13
        self.assertLessEqual(degree, 22000)
        self.assertLessEqual(2 * 22000 + 6 - 1, 44005)

    def test_leading_exponents(self):
        # r(r-1)/2, n log D and r log(n(D+6)+1) contribute at orders
        # Q^2 and Q log Q. For a fixed setting the final base has degree 2.
        chain = 3 * 2
        self.assertEqual(F(chain**2, 2), 18)
        self.assertEqual(20 * 2 + chain * 3, 58)
        fixed_chain = 2 * 2
        self.assertEqual(F(fixed_chain**2, 2), 8)
        self.assertEqual(fixed_chain * 2, 8)


if __name__ == "__main__":
    unittest.main()
