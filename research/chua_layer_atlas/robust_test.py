"""Regression and rejection checks for componentwise parameter tolerances."""

import json
import unittest
from decimal import Decimal, localcontext
from itertools import pairwise, product

from flint import arb as b
from flint import arb_mat as mat

from robust import ROOT, bound, design, knot_name, setup, word_rows
from validate import shifted


class BoxTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from lift import solve

        cls.direct = solve("CR", "S08")
        cls.symmetric = solve("CRL", "S08")

    def test_derivative_enclosures(self):
        # Compare with ordinary 3D affine flight propagation at the
        # corners of the 4D box, using the equilibrium decomposition.
        _, _, beta, _, _, _, _, blocks = setup(self.direct)
        r = b("1e-8")
        Jp, p = bound(blocks, beta, r, True)
        for corner in product([-1, 1], repeat=4):
            q = mat([[s * r] for s in corner])
            field = shifted(q.entries()[1:])
            delta = Jp * q
            for i, (W0, X, t, side) in enumerate(blocks):
                A, c = field(beta + q[0, 0], side)
                start = mat(3, 1, X.entries()[:3])
                Y = c + (A * t).exp() * (start - c)
                W = p[i][1]
                for j in range(3):
                    self.assertTrue((W * X)[j, 0].contains(Y[j, 0]))
                    self.assertTrue(
                        ((W0 * X)[j, 0] + delta[3 * i + j, 0]).contains(Y[j, 0])
                    )

    def test_both_closures_and_negative_member(self):
        for row, sign in [(self.direct, -1), (self.symmetric, 1)]:
            out = design(row, sign)
            self.assertEqual(out["x"], row["states"][0][0] * sign)
            self.assertIsNone(out["polygon_sha256"])
            self.assertEqual(out["symmetric"], row["inv"] == -1)
            self.assertGreater(b(out["radius"]), 0)
            for record in [out["joint"], out["beta_only"]]:
                self.assertLess(b(record["log_volume"]), 0)
                self.assertTrue(b(record["period_range"]).contains(b(out["period"])))
                for k in ["image_ratio", "contraction", "opposite_seam"]:
                    self.assertLess(b(record[k]), 1)
            self.assertEqual(design(row, sign, radii=out), out)

    def test_saved_records(self):
        path = ROOT / "results/chua-robust"
        cards = json.loads((path / "boxes.json").read_text())
        extra = json.loads((path / "more.json").read_text())
        self.assertEqual(len(cards), 34)
        archive = {a["id"]: a for a in word_rows(None)}
        self.assertEqual(len(extra), 389)
        self.assertEqual(extra.keys(), archive.keys())
        for key, row in extra.items():
            ref = archive[key]
            self.assertEqual(row["knot"], ref["knot"])
            self.assertEqual(row["beta"], ref["beta"])
            self.assertEqual(row["peaks"], int(ref["peaks"]))
            self.assertEqual(row["returns"], int(ref["upward_returns"]))
        originals = {row["beta"]: row for row in cards.values()}
        words = {row["beta"]: row for row in extra.values()}
        self.assertEqual(len(words), 389)
        self.assertEqual(len(originals.keys() & words.keys()), 19)
        for beta in originals.keys() & words.keys():
            a, z = originals[beta], words[beta]
            for field in ("period", "polygon_sha256", "radius", "beta_radius"):
                self.assertEqual(a[field], z[field])
        with localcontext() as ctx:
            ctx.prec = 100
            intervals = sorted(
                (Decimal(x["beta"]), Decimal(x["beta_radius"]))
                for x in (originals | words).values()
            )
            self.assertEqual(len(intervals), 404)
            for (p, r), (q, s) in pairwise(intervals):
                self.assertLess(p + r, q - s)
            outside = set()
            for key, record in (cards | extra).items():
                beta = Decimal(record["beta"])
                delta = abs(Decimal.from_float(float(beta)) - beta)
                if delta > Decimal(record["radius"]):
                    outside.add(key)
                self.assertLessEqual(delta, Decimal(record["beta_radius"]))
                self.assertGreaterEqual(Decimal(record["radius"]), Decimal("5e-17"))
                self.assertGreaterEqual(
                    Decimal(record["beta_radius"]), Decimal("5e-16")
                )
            self.assertEqual(outside, {"S08_CRLLLLLLLL", "E05_CRLLLLLLLL"})
        for key, out in (cards | extra).items():
            with self.subTest(key=key):
                self.assertRegex(out["polygon_sha256"], r"^[0-9a-f]{64}$")
                self.assertNotIn(out["knot"], (None, "unresolved"))
                self.assertGreater(b(out["beta_radius"]), b(out["radius"]))
                self.assertGreater(b(out["radius"]), 0)
                for k, r in [("joint", "radius"), ("beta_only", "beta_radius")]:
                    a = out[k]
                    self.assertEqual(a["radius"], out[r])
                    self.assertLess(b(a["log_volume"]), 0)
                    self.assertTrue(b(a["period_range"]).contains(b(out["period"])))
                    for field in ("image_ratio", "contraction", "opposite_seam"):
                        self.assertLess(b(a[field]), 1)

    def test_connected_sum_names(self):
        pair = "T(2,-3) # T(2,3)"
        self.assertEqual(knot_name(pair + " # unknot"), pair)
        self.assertEqual(knot_name("unknot"), "unknot")

    def test_wide_or_mislabeled(self):
        with self.assertRaises((AssertionError, ArithmeticError)):
            design(self.direct, radii={"radius": "0.02", "beta_radius": "0.02"})
        with self.assertRaisesRegex(AssertionError, "period"):
            design(dict(self.direct, period="111.2"))
        with self.assertRaises(ValueError):
            design(dict(self.direct, offsets=["0.1", "0", "0"]))
        with self.assertRaisesRegex(AssertionError, "symmetric"):
            design(self.symmetric, sign=-1)


if __name__ == "__main__":
    unittest.main()
