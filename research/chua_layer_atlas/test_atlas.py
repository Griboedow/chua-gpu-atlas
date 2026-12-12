"""Cross-check the general section search, marker and independent orbit proofs."""

import unittest
from decimal import Decimal

from flint import arb

from card import describe
from forecast import predict
from section import circuit_offsets, find
from time_box import prove_bounds
from validate import normalized, patch


class AtlasTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        (cls.row,) = [
            v["root"] for v in find(4, "14.227785", "0.044048", "-0.153682", level=26)
        ]

    def test_domain_and_section(self):
        prove_bounds()
        c = describe(self.row, samples=6)
        self.assertFalse(c["both_outer_regions"])
        self.assertEqual(len(c["members"]), 2)
        self.assertEqual(c["members"][0]["knot"], "unknot")
        self.assertEqual(c["members"][0]["txyz"][2][1], -c["members"][1]["txyz"][2][1])
        self.assertEqual(c["peaks"], 4)
        self.assertEqual(find(4, "14.227785", "-1", "0", level=12), [])
        (other,) = find(4, "14.227785", "-0.044048", "0.153682", level=26, start=-1)
        self.assertEqual(other["root"]["regions"], [-1, 0, -1, 0])
        self.assertTrue(arb(c["period"]).overlaps(arb(other["proof"]["full_period"])))

    def test_marker_and_fixed_prediction(self):
        with self.assertRaises((ValueError, ArithmeticError)):
            predict(self.row, [0, 0, 0], limit=1)
        out = predict(self.row, ["0.000001", "0", "0", "0.00000000000000000001"])
        self.assertEqual(Decimal(out["beta"]), Decimal("14.22778500000000000001"))
        proof = patch(out, ["0.000001", "0", "0"])
        self.assertEqual(proof["full_period_x_maxima"], 4)
        marked = normalized(self.row)
        self.assertTrue(arb(marked["beta"]) > arb(self.row["beta"]))
        self.assertTrue(
            abs(arb(marked["beta"]) - arb("14.22778519454159")) < arb("1e-14")
        )

    def test_absolute_circuit(self):
        self.assertEqual(circuit_offsets("9,-8/7,-5/7"), ["0"] * 3)
        self.assertEqual(circuit_offsets("9.01,-1.15,-0.71"), ["1/100", "-1/140", "3/700"])
        (hit,) = find(4, "14.227785", "0.044048", "-0.153682",
                      offsets=circuit_offsets("9,-8/7,-5/7"), level=26)
        self.assertEqual(hit["root"], self.row)

    def test_bad_seam(self):
        with self.assertRaises(AssertionError):
            patch(dict(self.row, regions=[-1, 0, -1, 0]))
