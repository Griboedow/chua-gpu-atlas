import json
import math
import unittest
from decimal import Decimal as D

from design import INDEX, RESULTS, attach_window, build, invert, read, search, tolerance
from width import prediction, score
from width_summary import inside64


class TestWidth(unittest.TestCase):
    def test_slope_and_quadrature(self):
        line = (RESULTS / "chua-peak-search/peaks.jsonl").read_text().splitlines()[0]
        r = json.loads(line)
        single = prediction(r, quadrature=False)
        self.assertNotIn("interior", single)
        w = prediction(r, extra=16)
        self.assertEqual(single["tangent"], w["tangent"])
        self.assertLess(float(score([w])["K3"]["interior"]), 3e-9)
        self.assertRaises(ValueError, score, [w, w])

    def test_score_tables(self):
        for name, n, error in (("markers", 38, 5.1e-6), ("peaks", 115, 3e-9)):
            s = score(read("chua-width/" + name + ".json"))
            self.assertEqual(len(s), n)
            self.assertTrue(all(float(r["interior"]) < error for r in s.values()))
        self.assertGreater(float(s["K10"]["tangent"]), 0.35)
        self.assertFalse(s["K75"]["binary64_inside"])

    def test_rounding(self):
        a, b = D(1), D(math.nextafter(1, 2))
        self.assertFalse(inside64(a, b))
        self.assertTrue(inside64(D("0.99999999999999999999999"), b))

    def test_rounding_guarantee(self):
        for row in json.loads(INDEX.read_text()):
            for name, tol in [
                ("joint_places", "radius"),
                ("beta_places", "beta_radius"),
            ]:
                if row[tol]:
                    d = row[name]
                    self.assertLessEqual(D("0.5").scaleb(-d), D(row[tol]))
                    if d:
                        self.assertGreater(D(5).scaleb(-d), D(row[tol]))

    def test_index(self):
        rows = build()
        self.assertEqual(rows, json.loads(INDEX.read_text()))
        boxed = [r for r in rows if r["radius"]]
        self.assertEqual(len(boxed), 423)
        self.assertEqual(len({r["beta"] for r in boxed}), 404)
        self.assertEqual(
            sum(r["binary64_inside"] is False for r in rows if r["source"] == "peak"),
            94,
        )
        for r in rows:
            self.assertLessEqual(
                abs(D(r["rounded_beta"]) - D(r["beta"])), D(r["beta_radius"])
            )
        a = search(
            rows, peaks=25, knot="T(2,5)", joint=tolerance("2.18e-8"), certified=True
        )
        self.assertIn("A04", {r["id"] for r in a})
        self.assertFalse(
            search(rows, record="A04", joint=tolerance("2.1800000000000001e-8"))
        )
        b = search(rows, record="A04", knot="T(2,-5)")[0]
        original = search(rows, record="A04")[0]
        self.assertEqual(D(b["y"]), D(original["y"]).copy_negate())
        self.assertEqual(invert(b)["knot"], original["knot"])
        self.assertFalse(search(rows, peaks=2))
        self.assertEqual(search(rows, peaks=75, order="width")[0]["id"], "P75")
        self.assertFalse(search(rows, record="K75", beta_only=D("1e-50")))
        self.assertTrue(search(rows, record="K75", beta_only=D("1e-60")))

    def test_layer_windows(self):
        rows = {r["id"]: r for r in build()}
        self.assertEqual(sum(r["window"] is not None for r in rows.values()), 250)
        selected = [r for r in rows.values() if "window_chart" in r]
        self.assertEqual(len(selected), 135)
        self.assertEqual(len({r["window_chart"] for r in selected}), 129)
        for r in selected:
            anchor = rows[r["window_chart"]]
            for key in ("beta_lower", "beta_upper", "window"):
                self.assertEqual(r[key], anchor[key])
        self.assertEqual(rows["S03"]["window_chart"], "S08_CRLLR")
        self.assertEqual(rows["S05"]["window_chart"], "S08_CRLRR")
        class_slice = read("chua-join/classical.json")[0]
        bad = dict(rows[class_slice["id"]], beta="14")
        self.assertRaises(ValueError, attach_window, bad, class_slice)
        bad = dict(rows[class_slice["id"]], window="[0.1 +/- 1e-30]")
        self.assertRaises(ValueError, attach_window, bad, class_slice)


if __name__ == "__main__":
    unittest.main()
