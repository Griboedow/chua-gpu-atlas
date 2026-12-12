"""Regression tests for the forecast stage and the two independent checks."""

import unittest
from decimal import Decimal, localcontext
from unittest.mock import patch

from flint import arb, ctx

from accuracy import check, forecast, predicted_period, upper
from precise import precise

# One base seed from seeds.py. No target data are supplied.
SEED = {
    "id": "S08",
    "beta": "14.329910049401471712077353641381248660",
    "inv": -1,
    "regions": [-1, 0, -1, 0],
    "states": [
        [
            -1,
            "-0.11706569887079115227440381227585933682",
            "0.43866285245194109081438007446564217101",
        ],
        [
            -1,
            "0.27038896181348510555366181194537430041",
            "1.1279703617528099944931032892796547683",
        ],
        [
            -1,
            "-0.096764376177755249532070378255490438776",
            "0.10391458361225500438677219007413386834",
        ],
        [
            -1,
            "0.38235336121900046603086723309985595367",
            "1.5683645554516149970970415533230977416",
        ],
    ],
    "t": [
        "1.5021391996522641281395856998762887267",
        "0.60249078141616866344989831801941232552",
        "1.4277285051339858655645292266898025055",
        "1.9134456751262005398867035935570672475",
    ],
}
SHIFT = ["0.006", "-0.00035", "0.00027"]


class AccuracyTests(unittest.TestCase):
    def test_forecast_before_check(self):
        with (
            patch("accuracy.normalized", side_effect=AssertionError),
            patch("accuracy.patch", side_effect=AssertionError),
        ):
            p = forecast(SEED, SHIFT)
        with ctx.workdps(16):
            result = check(p)
            self.assertEqual(ctx.dps, 16)
        self.assertEqual(result["predicted_beta"], p["beta"])
        self.assertEqual((result["peaks"], result["returns"]), (5, 1))
        with ctx.workdps(125):
            beta = arb(result["marker_beta"])
            bound = arb(result["beta_error_upper"])
            self.assertTrue(abs(beta - arb(p["beta"])) < bound < arb("1e-32"))
            self.assertTrue(beta.rad() < arb("1e-41"))
            duration = arb(result["marker_period"])
            period = arb(result["predicted_period"])
            gap = arb(result["period_error_upper"])
            self.assertTrue(abs(duration - period) < gap < arb("1e-32"))
            self.assertTrue(duration.rad() < arb("1e-40"))
            with localcontext() as dc:
                dc.prec = 180
                self.assertEqual(
                    Decimal(result["predicted_period"]), 2 * sum(map(Decimal, p["t"]))
                )
            for k in ("marker_ratio_upper", "fixed_ratio_upper"):
                self.assertTrue(0 < arb(result[k]) < 1)

    def test_direct_and_half_period(self):
        for inv, leading in ((1, "1"), (-1, "2")):
            p = {"inv": inv, "t": ["1", "1e-185"]}
            with localcontext() as dc:
                dc.prec = 10
                self.assertEqual(
                    predicted_period(p), leading + "." + "0" * 184 + leading
                )

    def test_local_polynomials(self):
        p = precise(SEED, ["-0.002", "0.0001", "0"], steps=2, jets=True)
        a, b = p["beta_coefficients"]
        with localcontext() as dc:
            dc.prec = 100
            self.assertLess(abs(sum(map(Decimal, a)) - Decimal(b[0])), Decimal("1e-31"))
            self.assertLess(
                abs(sum(map(Decimal, b)) - Decimal(p["beta"])), Decimal("1e-47")
            )

    def test_budget_and_failed_certificate(self):
        with self.assertRaisesRegex(ArithmeticError, "unresolved"):
            forecast(SEED, SHIFT, order=2, limit=1)
        p = forecast(SEED, SHIFT, tolerance="1e-18", order=10)
        with self.assertRaisesRegex(ArithmeticError, "exceeds tolerance"):
            check(dict(p, tolerance="1e-60"))
        with self.assertRaises(ValueError):
            forecast(p, SHIFT)

    def test_upper_rounds_outward(self):
        x = "[1.00000000000000000000009e-38 +/- 9e-56]"
        with ctx.workdps(125):
            self.assertTrue(arb(x) < arb(upper(x)))
