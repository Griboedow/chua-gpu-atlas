"""Small regressions independent of the full continuation run."""

import json
import unittest
from decimal import Decimal
from pathlib import Path

from approach import SHIFT
from branch_path import system, vect
from flight_bounds import verify_flights
from flint import arb as b
from flint import ctx
from test_accuracy import SEED
from validate import data


class BranchTests(unittest.TestCase):
    def test_projected_derivative(self):
        # Deliberately off a root. Exercise both time directions and the
        # multiplier seam including the time variations and both parameters.
        with ctx.workdps(85):
            word = (1, -1, -1)
            y = [b(i % 7 - 3) / 8 for i in range(37)]
            for j in range(2, 18, 3):
                y[j] = b(1) + j / b(15)
            y[18] = b("0.42")
            args = word, list(map(b, SHIFT))
            beta = b("14.55")
            _, J, g = system(y, beta, *args)
            v = vect([b(i % 11 - 5) / 13 for i in range(len(y))])
            h = b("1e-22")
            base = vect(y)
            plus = system((base + v * h).entries(), beta + h, *args)[0]
            minus = system((base - v * h).entries(), beta - h, *args)[0]
            difference = (plus - minus) / (2 * h) - J * v - g
            self.assertTrue(all(abs(e) < b("1e-38") for e in difference.entries()))

    def test_first_exits_half_period(self):
        word, sign = data(SEED)
        y = [b(s) for u, t in zip(SEED["states"], SEED["t"]) for s in (*u[1:], t)]
        counts = verify_flights(
            [*y, b(0)], b(SEED["beta"]), word, sign, SHIFT, details=True
        )
        self.assertEqual((counts["peaks"], counts["returns"]), (5, 1))

    def test_published_path(self):
        folder = Path(__file__).resolve().parents[2] / "results/chua-layer-forecast"
        path = json.loads((folder / "branch-path.json").read_text())
        other = json.loads((folder / "continuation.json").read_text())
        self.assertEqual(path["id"], other["id"])
        self.assertEqual(path["direction"], other["direction"])
        self.assertTrue(
            b(path["fold_beta"]).overlaps(b(other["fold"]["stationary_beta"]))
        )
        self.assertTrue(
            b(path["fold_fraction"]).overlaps(b(other["fold"]["stationary_fraction"]))
        )
        self.assertEqual(
            sum(r["charts"] for r in path["segments"]), path["chart_count"]
        )
        self.assertTrue(all(Decimal(r["ratio_upper"]) < 1 for r in path["segments"]))
        fractions = {r["start"] for r in path["segments"]}
        self.assertTrue(all(m["fraction"] in fractions for m in other["markers"]))
