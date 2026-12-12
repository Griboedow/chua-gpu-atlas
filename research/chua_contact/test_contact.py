"""Regression cases for affine, switching and nontransverse time slabs."""

import json
import unittest
from pathlib import Path

from contact import demo, enclose, field
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx


def state_part(D):
    return mat(3, 3, [D[i, j] for i in range(3) for j in range(3)])


class ContactTests(unittest.TestCase):
    def setUp(self):
        prec = ctx.prec
        self.addCleanup(setattr, ctx, "prec", prec)
        ctx.dps = 80
        self.parameters = [b(9), b(100) / 7, -b(9) / 7, b(18) / 7]

    def test_examples(self):
        readings = demo()
        path = (
            Path(__file__).resolve().parents[2] / "results/chua-contact/contacts.json"
        )
        self.assertEqual(readings, json.loads(path.read_text()))
        for r in readings:
            if r["steps"] == 1024:
                self.assertLess(b(r["state_width"]), b("5e-14"))
                self.assertLess(b(r["derivative_width"]), b("1.11e-4"))

    def test_three_equilibria(self):
        p = self.parameters
        dt = b(1) / 20
        for sign in (-1, 0, 1):
            x = sign * (1 - p[2] / p[3])
            S = [x, b(0), -x]
            Y, D, count = enclose(S, p, dt, 8)
            self.assertEqual(count, 0)
            for i in range(3):
                self.assertTrue(Y[i].overlaps(S[i]))
                self.assertTrue(D[i, 7].contains(0))
            A = mat([[-(p[3] if sign else p[2]), 9, 0], [1, -1, 1], [0, -p[1], 0]])
            U = state_part(D)
            self.assertTrue(U.overlaps((A * dt).exp()))
            # Differentiate Phi(X_eq(p),p) = X_eq(p).
            for j, dx in enumerate([0, 0, -sign / p[3], sign * p[2] / p[3] ** 2]):
                for i, k in enumerate([1, 0, -1]):
                    self.assertTrue(D[i, 3 + j].overlaps(dx * (k - U[i, 0] + U[i, 2])))

    def test_inversion_and_time_reversal(self):
        for z in (-b(1), -b(8) / 7):
            p = self.parameters
            X = [b(1), -b(1) / 7, z]
            dt = b(1) / 100
            Y, D, _ = enclose(X, p, dt, 64)
            Z, H, _ = enclose([-v for v in X], p, dt, 64)
            back, G, _ = enclose(Y, p, -dt, 64)
            M = state_part(G) * state_part(D)
            for i in range(3):
                self.assertTrue(Y[i].overlaps(-Z[i]))
                self.assertTrue(back[i].overlaps(X[i]))
                self.assertTrue(D[i, 7].overlaps(field(Y, p)[i]))
                for j in range(8):
                    self.assertTrue(D[i, j].overlaps(H[i, j] * (1 if j < 3 else -1)))
                for j in range(3):
                    self.assertTrue(M[i, j].contains(int(i == j)))

    def test_determinant_response(self):
        # The determinant provides a separate reading of residence in the middle.
        p = self.parameters
        T = b(1) / 100
        for m, z, c in [(2, -b(1), b(9) / 14), (3, -b(8) / 7, -p[1] * p[2] / 6)]:
            for d in (b("1e-6"), b("1e-7")):
                _, D, _ = enclose([1 - d, -b(1) / 7, z], p, T, 1024)
                L = (state_part(D).det().log() + (1 + p[3]) * T) / (p[3] - p[2])
                Q = L * ((c / d) ** (b(1) / m))
                self.assertTrue(abs(Q - 1) < b("0.02"))

    def test_invalid_inputs(self):
        for p in ([7, 14, -1, 2], [9, 14, -1, 4], [9, 14, -1], [9, 14, "nan", 2]):
            with self.assertRaises(ValueError):
                enclose([1, 0, 1], p, "1/100", 1)
        with self.assertRaises(ValueError):
            enclose([1, 0, 0], self.parameters, 1, 0)


if __name__ == "__main__":
    unittest.main()
