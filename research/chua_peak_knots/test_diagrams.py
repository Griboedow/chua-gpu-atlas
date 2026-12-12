"""Small checks against independent oriented diagrams and dense integer matrices."""

import random
import unittest

import regina
from alexander import absolute_determinant, evaluations
from certify import read, read_pd, reference, signature
from classes import expansion, odd_part
from flint import fmpz_mat
from jones3 import jones_coefficients


class KnotTests(unittest.TestCase):
    def test_sparse(self):
        rng = random.Random(127)
        for n in range(1, 21):
            for _ in range(8):
                dense = [
                    [rng.choice((0, 0, 0, 1, -1, 2, -3)) for _ in range(n)]
                    for _ in range(n)
                ]
                rows = [{j: x for j, x in enumerate(r) if x} for r in dense]
                self.assertEqual(
                    absolute_determinant(rows), abs(int(fmpz_mat(dense).det()))
                )

    def test_signed_torus_knots(self):
        for p, q in ((2, 3), (2, 5), (3, 5), (4, 7)):
            knot = reference(p, q)
            mirror = reference(p, -q)
            self.assertNotEqual(signature(knot), signature(mirror))
            det = q if p % 2 == 0 else 1
            value = (det, int(odd_part(f"T({p},{q})")))
            for k in (knot, mirror):
                self.assertEqual(evaluations(read_pd(k)), value)
                k.reverse()
                self.assertEqual(evaluations(read_pd(k)), value)

    def test_connected_sum(self):
        knot = reference(2, 5)
        knot.composeWith(reference(2, -5))
        self.assertEqual(evaluations(read_pd(knot)), (25, 121))

    def test_jones_skein(self):
        # Compare with the full polynomial on the original integer diagrams.
        data = read("chua-peak-knots/diagrams.json")
        for key in ("K3", "K8", "K9", "K12", "K14", "K16", "K17", "K18"):
            knot = regina.Link.fromSig(data[key]["signature"])
            first = jones_coefficients(knot)
            knot.reverse()
            self.assertEqual(jones_coefficients(knot), first)
            regina.RandomEngine.reseedWithDefault()
            knot.simplify()
            poly = knot.jones()
            terms = [
                (i, int(str(poly[i]))) for i in range(poly.minExp(), poly.maxExp() + 1)
            ]
            self.assertEqual(first, expansion(terms))

    def test_chirality(self):
        data = read("chua-peak-knots/diagrams.json")
        for key in ("K35", "K38", "K41"):
            knot = regina.Link.fromSig(data[key]["signature"])
            second, third = jones_coefficients(knot)
            self.assertEqual(third == 0, key == "K41")
            knot.reflect()
            self.assertEqual(jones_coefficients(knot), (second, -third))

    def test_alexander(self):
        # Compare with Regina's complete polynomial on three small diagrams.
        for sig in (
            "fabcdeabcdevf-p",
            "mabcdefgahijcdkflbhijkelgl1mnaaaa",
            "pabcdeabcdefghijkglmniokflmnhojvfZYY-paaa",
        ):
            knot = regina.Link.fromSig(sig)
            poly = knot.alexander()

            def at(x, poly=poly):
                return abs(
                    sum(int(str(poly[j])) * x**j for j in range(poly.degree() + 1))
                )

            self.assertEqual(
                evaluations(read_pd(knot)), (at(-1), at(2) // (at(2) & -at(2)))
            )


if __name__ == "__main__":
    unittest.main()
