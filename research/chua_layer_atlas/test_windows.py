"""Small regressions using the compact seed list in the repository."""

import json
import unittest
from decimal import Decimal
from pathlib import Path

import numpy as np

from narrow import narrow_window
from peak_windows import expand
from window import BASE, window

SOURCE = Path(__file__).resolve().parents[2] / "results/chua-peak-search/peaks.jsonl"


class WindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rows = [json.loads(line) for line in SOURCE.read_text().splitlines() if line]
        cls.seeds = {r["K"]: expand(r) for r in rows if r["K"] in {4, 7, 10, 19}}

    def test_lower_fold_and_derivatives(self):
        row = self.seeds[4]
        obj = window(row, roots=True)
        self.assertEqual(obj["lower"]["mark"], 1)
        self.assertGreater(obj["lower"]["fold_curvature"], 0)
        self.assertEqual(obj["upper"]["root"]["mark"], -1)
        h = 2.0e-6
        offset = np.array([0, h, 0])
        u = window(row, np.array(BASE) + offset, gradient=False)
        v = window(row, np.array(BASE) - offset, gradient=False)
        self.assertAlmostEqual(
            obj["gradient"][1], (u["beta"] - v["beta"]) / (2 * h), delta=1e-5
        )
        self.assertAlmostEqual(
            obj["width_gradient"][1], (u["width"] - v["width"]) / (2 * h), delta=1e-5
        )

    def test_half_return(self):
        row = self.seeds[7]
        obj = window(row)
        self.assertEqual(obj["lower"]["event"], "half_minus_unit")
        self.assertLess(obj["upper"]["fold_curvature"], 0)
        self.assertAlmostEqual(
            obj["width"], float(narrow_window(row, digits=60)["width"]), delta=1e-11
        )

    def test_coalescence(self):
        obj = narrow_window(self.seeds[10], roots=True, digits=60)
        edge = obj["upper"]
        self.assertEqual(edge["event"], "period_halving_limit")
        self.assertEqual(edge["parent"]["mark"], -1)
        self.assertEqual(edge["parent_peaks"], 5)
        self.assertEqual(obj["peaks"], 10)

    def test_sub_ulp(self):
        obj = narrow_window(self.seeds[19], digits=60)
        a, b = [Decimal(obj[k]["beta"]) for k in ("lower", "upper")]
        self.assertEqual(float(a), float(b))
        self.assertLess(a, b)
        self.assertLess(abs((b - a) / Decimal(obj["width"]) - 1), Decimal("1e-23"))


if __name__ == "__main__":
    unittest.main()
