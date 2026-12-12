import json
import math
import unittest
from decimal import Decimal as D
from decimal import localcontext

from corner import check as check_corner
from design import INDEX, RESULTS, build, invert, read, search, tolerance
from predict_layer import CLASSICAL, predict, records
from scan import census, lookup, supplement
from width import prediction, score
from width_summary import inside64
from window_index import attach_window, enclosure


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
        peaks = {
            r["id"]: r["knot"]
            for r in rows
            if r["source"] == "peak" and r["topology"] == "certified"
        }
        for k, r in read("chua-extended-knots/peaks.json").items():
            self.assertEqual(peaks[k], r["knot"])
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
        self.assertEqual(sum(r["window"] is not None for r in rows.values()), 538)
        selected = [r for r in rows.values() if "window_chart" in r]
        self.assertEqual(len(selected), 538)
        self.assertEqual(len({r["window_chart"] for r in selected}), 514)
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

    def test_predictions(self):
        rows = records()
        self.assertEqual(len(rows), 541)
        for key, row in rows.items():
            r = predict(row)
            self.assertEqual(r["id"], key)
            self.assertTrue(r["regina_signature"])
            self.assertGreater(int(r["alexander_2_odd"]), 0)
            if r["symmetric"]:
                self.assertEqual(int(r["jones_3"]), 0)
            self.assertEqual(r["width"], row["window"])
            self.assertEqual(r["short_beta"], row["short_beta"])
            self.assertEqual(r["center_radius"], row["center_radius"])
            self.assertEqual(r["J"], len(row["word"]))
            self.assertEqual(r["outward_word"], row["word"])
        changed = (CLASSICAL[0], CLASSICAL[1], CLASSICAL[2] + CLASSICAL[0] / 3000)
        self.assertRaisesRegex(
            ValueError, "classical scan", predict, rows["E09"], changed
        )
        self.assertRaisesRegex(ValueError, "cache", predict, rows["E12"], changed)

    def test_controls_and_diagrams(self):
        rows = records()
        new = read("chua-peak-knots/diagrams.json")
        self.assertEqual(len(new), 106)
        self.assertEqual(len({r["alexander_2_odd"] for r in new.values()}), 106)
        self.assertEqual(sum(r["topology"] == "nontrivial" for r in rows.values()), 104)
        self.assertEqual(rows["K75"]["determinant"], 475)
        self.assertEqual(rows["K8"]["knot"], "T(2,5)")
        for key in new:
            self.assertEqual(
                predict(rows[key])["regina_signature"], new[key]["signature"]
            )
        corner = read("chua-classical/corner.json")
        self.assertEqual(
            check_corner(rows, [dict(r) for r in corner["windows"]]), corner
        )
        with localcontext() as c:
            c.prec = 400
            for r in corner["windows"]:
                l, L = enclosure(r["beta_lower"])
                h, H = enclosure(r["beta_upper"])
                w, W = enclosure(r["width"])
                self.assertTrue(L < D(r["short_beta"]) < h)
                self.assertTrue(w <= H - l and h - L <= W)
                self.assertGreater(D(r["gap_lower_bound"]), D("0.03913"))
                m, gap = D(r["center_beta"]), D(r["center_radius"])
                self.assertTrue(L < m - gap < m + gap < h)

    def test_precision_and_coverage(self):
        rows = build()
        extra = supplement()
        report = read("chua-global/scan.json")
        self.assertEqual(extra, report.pop("supplement"))
        extended = report.pop("combined")
        links = read("chua-doubled/adjacency.json")
        self.assertEqual(census(rows, links), report)
        self.assertEqual(
            census(rows, links + read("chua-doubled/intermediate-links.json"), extra),
            extended,
        )
        self.assertRaises(ValueError, census, rows, links[1:])
        self.assertEqual(extended["all_control_windows"], 380)
        self.assertEqual(extended["positive_gap"], 133359)
        self.assertEqual(extended["no_binary64"], 94)
        self.assertEqual(len(extended["shared_endpoint"]), 24)
        self.assertEqual(len(extended["strict_containment"]), 3)
        rows.extend(extra)
        by_id = {r["id"]: r for r in rows}
        for tag, n in (("K38", 4), ("K21", 3), ("K61", 2), ("S08_CR", 2)):
            q = lookup(rows, D(by_id[tag]["short_beta"]))
            self.assertEqual(q["certified_cycles"], n)
            self.assertEqual(q["near_endpoint"], [])
        self.assertRaises(ValueError, lookup, rows, D("NaN"))
        self.assertEqual(lookup(rows, D(14))["certified_cycles"], 0)
        self.assertEqual(by_id["K137"]["min_places"], 99)
        center = D(by_id["K137"]["beta_lower"][1:].split()[0])
        self.assertIn("K137", lookup(rows, center)["near_endpoint"])
        with localcontext() as c:
            c.prec = 400
            for r in rows:
                l, L = enclosure(r["beta_lower"])
                h, H = enclosure(r["beta_upper"])
                d = r["min_places"]
                self.assertLess(L, D(r["short_beta"]))
                self.assertLess(D(r["short_beta"]), h)
                self.assertEqual(-D(r["short_beta"]).as_tuple().exponent, d)
                self.assertGreaterEqual(
                    D(math.floor(l.scaleb(d - 1)) + 1).scaleb(1 - d), H
                )
                m, gap = D(r["center_beta"]), D(r["center_radius"])
                self.assertTrue(L < m - gap < m + gap < h)
                self.assertGreater(2 * gap, D(".999999") * (H - l))
                self.assertTrue(L < D(r["rounded_beta"]) < h)


if __name__ == "__main__":
    unittest.main()
