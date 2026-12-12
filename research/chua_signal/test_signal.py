import unittest
from fractions import Fraction as F

import numpy as np

if __package__:
    from .benchmark import sample
    from .crossing import invert, invert_voltage
    from .identify import coefficients, fit, parameters
else:
    from benchmark import sample
    from crossing import invert, invert_voltage
    from identify import coefficients, fit, parameters


class CrossingTests(unittest.TestCase):
    def test_exact_switches(self):
        for p in [
            (9, F(100, 7), 0, -F(8, 7), -F(5, 7)),
            (8, 12, F(1, 10), -F(6, 5), -F(3, 5)),
        ]:
            m0 = p[3]
            for sign in (-1, 1):
                for v0 in [F(3, 8), -F(3, 8), 0]:
                    x = F(sign)
                    y = (1 + m0) * x + v0
                    z = y - x

                    def derivatives(inner, p=p, x=x, y=y, z=z, v0=v0):
                        a, b, g, m, n = p
                        derivatives = [x]
                        for i in range(7 if v0 else 9):
                            diode = (m if inner else n) * x
                            if not inner and i == 0:
                                diode += (m - n) * x
                            x, y, z = a * (y - x - diode), x - y + z, -b * y - g * z
                            derivatives.append(x)
                        return derivatives

                    middle = derivatives(True)
                    outer = derivatives(False)
                    left, right = (
                        (middle, outer)
                        if sign * (middle[1] or middle[3]) > 0
                        else (outer, middle)
                    )
                    for rate in (1, F(11, 7)):
                        jets = [
                            [v * rate**k for k, v in enumerate(seq)]
                            for seq in (left, right)
                        ]
                        self.assertEqual(invert(*jets), (*p, y, z, rate))
                        raw = [[3 + 2 * a[0], *[2 * v for v in a[1:]]] for a in jets]
                        self.assertEqual(invert_voltage(*raw, sign), (*p, rate, 3, 2))
                    with self.assertRaises(ValueError):
                        invert(left[:-1], right[:-1])
                    bad = left.copy()
                    bad[-1] += 1
                    with self.assertRaises(ValueError):
                        invert(bad, right)

    def test_uncalibrated_single_level(self):
        # Both slopes on one side of the degeneracy, a genuine two-fold
        # ambiguity, free gain and the case where the swapped equation fails.
        alpha, beta, rate = 9, 14, F(11, 7)
        offset, gain = F(15, 2), F(6, 5)
        for m0, m1 in [
            (-F(3, 4), -F(1, 2)),
            (-F(8, 7), -F(5, 7)),
            (-F(1), -F(1, 2)),
            (-F(3, 2), -F(1)),
        ]:
            for side in (-1, 1):
                p = (alpha, beta, 0, m0, m1, rate)

                def jets(inner, m0=m0, m1=m1, side=side):
                    x = F(side)
                    y = (2 + m0) * x
                    z = F(0)
                    values = [offset + gain * x]
                    for i in range(1, 8):
                        slope = m0 if inner or i == 1 else m1
                        x, y, z = alpha * (y - (1 + slope) * x), x - y + z, -beta * y
                        values.append(gain * rate**i * x)
                    return values

                left, right = jets(True), jets(False)
                got = invert_voltage(left, right, side)
                self.assertEqual(got[:6], p)
                self.assertEqual(got[6:], (None, None) if m0 == -1 else (offset, gain))
                if m0 < -1 < m1:
                    other = invert_voltage(left, right, -side)
                    self.assertEqual(other[:6], (alpha, beta, 0, m1, m0, rate))
                    self.assertEqual(other[6:], (left[0] + side * gain / 2, gain / 2))
                else:
                    with self.assertRaises(ValueError):
                        invert_voltage(left, right, -side)

    def test_unswitched_ambiguity(self):
        # Distinct circuits with the same outer-region scalar equation.
        p = [9, 14, 0, -8 / 7, -5 / 7]
        A, B, C, _, _, e = coefficients(p)
        gamma = 0.1
        a = A - 1 - gamma
        d = (C + gamma * (a * (1 + gamma) - B)) / (a - gamma)
        alpha = d + a * (1 + gamma) - B
        q = [alpha, d - gamma, gamma, (a + e / d) / alpha - 1, a / alpha - 1]
        np.testing.assert_allclose(coefficients(q)[[0, 1, 2, 5]], [A, B, C, e])
        np.testing.assert_allclose(parameters(coefficients(q)), q)
        with self.assertRaises(ValueError):
            invert([1] * 8, [1] * 8)


class SamplingTests(unittest.TestCase):
    def test_invalid_signal(self):
        t = np.linspace(0, 2, 401)
        for x in [np.ones_like(t), np.zeros_like(t), np.sin(t), t * np.nan]:
            with self.assertRaises(ValueError):
                fit(t, x)
        with self.assertRaises(ValueError):
            fit(t**2, 2 * np.cos(5 * t))

    def test_orbit(self):
        p, t, xyz = sample("E06")
        estimate, yz, _ = fit(t, xyz[:, 0])
        np.testing.assert_allclose(list(estimate.values()), p, atol=2e-5, rtol=0)
        np.testing.assert_allclose(yz, xyz[:, 1:], atol=2e-5, rtol=0)

    def test_positive_loss(self):
        p, t, xyz = sample("off-slice")
        x = xyz[:, 0] + 0.001 * np.random.default_rng(38).standard_normal(len(t))
        estimate, yz, _ = fit(t, x)
        np.testing.assert_allclose(list(estimate.values()), p, atol=0.01, rtol=0)
        self.assertLess(np.sqrt(np.mean((yz - xyz[:, 1:]) ** 2)), 0.002)


if __name__ == "__main__":
    unittest.main()
