"""Small regressions for interval windows and the signed flip coefficient."""

import json
import unittest
from pathlib import Path

from flint import arb as b
from flint import ctx

from contrast import certify, coordinate_box, refine, weighted
from contrast_birth import coefficient
from contrast_flip import check_cell, mean_system, parent_test, proposal, split
from peak_windows import expand

BASE = Path(__file__).resolve().parents[2] / "results"


class ContrastTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        source = BASE / "chua-peak-search/peaks.jsonl"
        cls.rows = {x["K"]: x for x in map(json.loads, source.read_text().splitlines())}

    def test_reversed_window(self):
        arc = certify(expand(self.rows[19]), 1, 72)
        self.assertEqual((arc["peaks"], arc["returns"]), (19, 3))
        self.assertEqual((arc["lower"]["q"], arc["upper"]["q"]), (1, -1))
        self.assertLess(b(arc["beta_slope_at_zero"]), 0)
        self.assertTrue(
            b(arc["width"]).contains(b("3.16451992054070194897718e-17").mid())
        )

    def test_k10_cubic_against_full_system(self):
        # Compare the Lyapunov-Schmidt coefficient at the five-peak
        # parent with the derivative of the independently scaled equations.
        row = expand(self.rows[10])
        word = row["regions"][::2]
        with ctx.workdps(55):
            p = [
                b(c).mid()
                for (_, y, z), t in zip(row["states"], row["t"])
                for c in (y, z, t)
            ]
            p.append(b(row["beta"]).mid())
            p = refine(p, word, 1, b(0))
            x, d = split(p)
            hword = word[:4]
            u = proposal(x, hword, b(0))
            _, C, r, rho, *_ = check_cell(x, hword, b(0), d / 76**2)
            F, _, _ = mean_system(u, hword, b(0))
            err = weighted(C * F, r) / (1 - rho)
            v = coordinate_box(u, [h * err for h in r])
            parent = v[:24] + [v[-1]]
            slope, trans = coefficient(parent, hword, 1)
            _, J, R = mean_system(v, hword, b(0))
            self.assertTrue(slope.overlaps(J.solve(-R)[48, 0]))
            self.assertTrue(trans.overlaps(parent_test(parent, hword)))
            self.assertTrue(b("-13.869") < slope < b("-13.868"))
            self.assertTrue(824 < trans < 825)

    def test_recorded_branches(self):
        with ctx.workdps(100):
            base = BASE / "chua-contrast"
            arcs = json.loads((base / "contrast.json").read_text())
            events = json.loads((base / "birth.json").read_text())
            for key, event in events.items():
                self.assertEqual(event["beta"], arcs[key]["lower"]["beta"])
                self.assertEqual(event["criticality"], "supercritical")
            self.assertTrue(b("6.6897e49") < b(arcs["width_ratio"]) < b("6.6898e49"))
            k = arcs["K75"]
            self.assertLess(b(k["relative_shape_error_upper"]), b("1.37e-19"))
            for edge in ("lower", "upper"):
                x = b(k[edge]["beta"]) * 2**49
                self.assertTrue(8043929814836023 < x < 8043929814836024)


if __name__ == "__main__":
    unittest.main()
