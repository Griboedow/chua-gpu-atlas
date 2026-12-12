"""Composition checks and independently readable gates for the torus saddle."""

import hashlib
import json
import unittest

from torus_saddle import BASE, EXCURSION, b, saddle_center, setup, submatrix


class SaddleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f, cls.V, _, cls.beta = setup(100)
        cls.state = list(saddle_center(cls.f, cls.beta).entries())
        cls.cert = json.loads((BASE / "certificate.json").read_text())

    def test_return_and_determinant(self):
        value, J, _, arcs = self.f.evaluate(self.state, self.beta)
        for z, x in zip(value.entries(), self.state, strict=True):
            self.assertLess(abs(z - x), b("1e-68"))
        # Liouville factor. The section normal velocity is 9*y here.
        exponent = b(0)
        for arc in arcs:
            trace = (-b(25) if arc["region"] else b(2)) / 7
            exponent += trace * arc["duration"]
        self.assertLess(
            abs(submatrix(J).det() - exponent.exp() * self.state[0] / value[0, 0]),
            b("1e-65"),
        )

    def test_second_jet(self):
        # A directional difference including both return coordinates and beta
        # catches missing mixed terms in the H-after-H composition.
        f = self.f
        delta = b("1e-18")
        direction = [b(2), b(-3), b(5)]

        def v(sign):
            p = [
                z + sign * delta * t
                for z, t in zip(self.state + [self.beta], direction, strict=True)
            ]
            return f.evaluate(p[:2], p[2], order=0)[0]

        plus, minus = v(1), v(-1)
        value, J, H, _ = f.evaluate(self.state, self.beta)
        for k in range(2):
            first = sum(J[k, i] * x for i, x in enumerate(direction))
            second = sum(
                H[k][i, j] * x * y
                for i, x in enumerate(direction)
                for j, y in enumerate(direction)
            )
            self.assertLess(
                abs(first - (plus[k, 0] - minus[k, 0]) / (2 * delta)), b("1e-24")
            )
            self.assertLess(
                abs(second - (plus[k, 0] + minus[k, 0] - 2 * value[k, 0]) / delta**2),
                b("1e-20"),
            )

    def test_contact_signs(self):
        cert = self.cert
        self.assertTrue(all(cert["gates"].values()))
        self.assertEqual(
            cert["center_source_sha256"],
            hashlib.sha256((BASE / "center.json").read_bytes()).hexdigest(),
        )
        for axis in ("beta", "a"):
            self.assertLess(b(cert["face_signs"][axis + "_lower"]["ball"]), 0)
            self.assertGreater(b(cert["face_signs"][axis + "_upper"]["ball"]), 0)
        for name in ("normal_curvature", "parameter_unfolding"):
            self.assertGreater(b(cert[name]["ball"]), 0)

    def test_code_and_counts(self):
        local, *positions = self.cert["sections"]
        self.assertEqual([x["chart"] for x in positions], list(range(EXCURSION)))

        def code(seq):
            return "".join(
                "C" if r["chart"] == 19 else "L" if b(r["yz"][0]) < b(".23675") else "R"
                for r in seq
            )

        for r in [local, *positions]:
            self.assertEqual(r["extrema"], [[2, 1, 1, 1, 0]] * 2)
            self.assertLess(b(r["yz"][0]), b(".238"))
            self.assertGreater(b(r["half_yz"][0]), b(".239"))
        for k in (0, 1, 17, 100):
            seq = positions[19:] + [local] * k + positions[:19]
            observed = "".join(c + "R" for c in code(seq))
            self.assertEqual(observed, "CRLRRR" + "LR" * (EXCURSION + k - 3))


if __name__ == "__main__":
    unittest.main()
