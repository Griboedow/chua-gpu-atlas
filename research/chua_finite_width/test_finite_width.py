"""Fast regression checks. Full trajectory replay uses verify.py and interior.py."""

import json
import re
import unittest
from pathlib import Path

from design import periods, ratio, tail
from flint import arb as b
from flint import ctx
from interior import certify
from predict import enclosures
from verify import closure, passage, prediction


class FiniteWidthTest(unittest.TestCase):
    def test_inverse(self):
        for k, ps in [
            (130, []),
            (135, [54]),
            (274, []),
            (275, [55, 110]),
            (280, [112]),
            (755, [151, 302]),
        ]:
            self.assertEqual(periods(k), ps)
        with ctx.workdps(145):
            self.assertTrue(b("6.970e23") < ratio(55, 110) < b("6.980e23"))
            self.assertTrue(b("8.7329e-26") < tail(54) < b("8.7382e-26"))
            self.assertTrue(tail(55) < tail(54))
            self.assertTrue(b("0.36831") < ratio(55, 54) < b("0.36876"))

    def test_domain(self):
        for method in (enclosures, certify):
            with self.assertRaises(ValueError):
                method(53)
            with self.assertRaises(TypeError):
                method(54.5)

    def test_uniform_bounds(self):
        with ctx.workdps(100):
            passage()
            closure()
            prediction()

    def test_parity_and_scale(self):
        with ctx.workdps(145):
            for p in (54, 55, 151, 1000, 100001):
                d, _, w = enclosures(p)
                self.assertTrue(d < 0 if p % 2 else d > 0)
                self.assertTrue(w > 0 and w < enclosures(p - 1)[2] if p > 54 else w > 0)
                self.assertTrue(b("57.16") < w / d**2 < b("57.24"))

    def test_published_intervals(self):
        # Detect unit and transcription errors in the reader-facing examples.
        path = (
            Path(__file__).resolve().parents[2] / "results/chua-finite-width/README.md"
        )
        rows = re.findall(
            r"\| (\d+) \| `([0-9.]+)` \| `([0-9.e-]+)` \|",
            path.read_text(encoding="utf-8"),
        )
        table = json.loads(path.with_name("settings.json").read_text())
        self.assertEqual(table, {k: {"center": c, "radius": r} for k, c, r in rows})
        self.assertEqual([int(row[0]) for row in rows], [54, 55, 110, 151, 302])
        with ctx.workdps(145):
            for p, c, r in rows:
                _, outer, width = enclosures(int(p))
                self.assertTrue(outer.contains(b(c, r)))
                self.assertTrue(b(".994") * width < 2 * b(r) < width)


if __name__ == "__main__":
    unittest.main()
