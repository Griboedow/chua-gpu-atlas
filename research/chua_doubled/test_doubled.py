"""Fast consistency checks. Full interval replay is in verify_doubled.py."""

import json
import unittest

from flint import arb as b
from flint import ctx
from verify_doubled import ROOT, doubled, fold, join, records, split


class DoubledTests(unittest.TestCase):
    def test_parity_rule(self):
        from quadratic_words import admissible, words

        self.assertEqual(doubled("CRLR"), "CRLRRRLR")
        for period in range(1, 11):
            for word in words(period):
                target = doubled(word)
                self.assertTrue(admissible(target))
                other = "L" if target[period] == "R" else "R"
                self.assertFalse(admissible(word + other + word[1:]))
        with self.assertRaises(ValueError):
            doubled("CL")

    def test_both_parent_signs(self):
        for half in (2, 3, 4, 5):
            n = 12 * half
            x = [b(i) for i in range(2 * n)] + [b(14)]
            self.assertEqual(fold(fold(x)), x)
            self.assertEqual(fold(x)[n], b((-1) ** half * n))
            self.assertEqual(fold(x)[n + 2], b(n + 2))
            y, d = split(x)
            self.assertTrue(d.contains(36 * half**2))
            for a, c in zip(join(y, -d.sqrt()), x, strict=True):
                self.assertTrue(a.contains(c))

    def test_parent_links(self):
        edges = json.loads((ROOT / "results/chua-doubled/adjacency.json").read_text())
        self.assertEqual(len({r["child"] for r in edges}), 18)
        edges += json.loads(
            (ROOT / "results/chua-doubled/intermediate-links.json").read_text()
        )
        self.assertEqual(len({r["child"] for r in edges}), 24)
        windows = {}
        for path in (
            "chua-doubled/classical.json",
            "chua-doubled/intermediate.json",
            "chua-classical/windows.json",
            "chua-symmetric/classical.json",
        ):
            for row in json.loads((ROOT / "results" / path).read_text()):
                windows[row["id"]] = row
        with ctx.workdps(90):
            for link in edges:
                child = windows[link["child"]]
                base, _, word = link["parent"].partition("_")
                self.assertEqual(base + "_" + doubled(word or "C"), link["child"])
                parent = windows[link["parent"]]
                self.assertEqual((link["shift"], link["sign"]), (0, 1))
                self.assertTrue(
                    b(child["beta_upper"]).overlaps(b(parent["beta_lower"]))
                )
                self.assertEqual(parent.get("lower_sign", -1), -1)

    def test_child_knots(self):
        def table(path):
            return json.loads((ROOT / "results" / path).read_text())

        links = table("chua-doubled/adjacency.json") + table(
            "chua-doubled/intermediate-links.json"
        )
        cables = {r["child"]: r for r in table("chua-doubled/cables.json")}
        polygons = table("chua-doubled/unknots.json")
        cards = {r["id"]: r for r in table("chua-design/index.json")}
        jones = table("chua-extended-knots/jones.json")
        extra = {"E05_CR", "S08_CR", "S11_CR"}
        self.assertEqual({r["parent"] for r in links} - extra, set(polygons))
        self.assertEqual(len(polygons), 21)
        for name, row in polygons.items():
            self.assertEqual(row["sha256"], jones[name]["sha256"])
            self.assertEqual(row["reduced_crossings"], 0)
            self.assertEqual(cards[name]["knot"], "unknot")
        self.assertEqual(len(cables), 9)
        self.assertEqual(sum(r["q"] == -3 for r in cables.values()), 6)
        for link in links:
            name, parent = link["child"], link["parent"]
            direct = len(name.split("_")[1]) % 4 == 0
            self.assertEqual(direct, name in cables)
            if name in extra:
                self.assertIn(parent, polygons)
                self.assertFalse(direct)
                continue
            knot, coeffs = "unknot", [[0, 1]]
            if direct:
                row = cables[name]
                self.assertEqual(row["parent"], parent)
                self.assertEqual(row["half_turns"], -1)
                self.assertEqual(row["q"], row["half_turns"] + 2 * row["writhe"])
                self.assertIn(row["q"], (-1, -3))
                if row["q"] == -3:
                    knot, coeffs = "T(2,-3)", [[-8, -1], [-6, 1], [-2, 1]]
            self.assertEqual(cards[name]["knot"], knot)
            self.assertEqual(jones[name]["coefficients"], coeffs)

    def test_window_table(self):
        rows = json.loads((ROOT / "results/chua-doubled/classical.json").read_text())
        index = json.loads((ROOT / "results/chua-design/index.json").read_text())
        cards = {row["id"]: row for row in index}
        self.assertEqual([x["id"] for x in rows], [x["id"] for x in records()])
        self.assertEqual(sum(row["parent_closure"] < 0 for row in rows), 12)
        with ctx.workdps(80):
            for row in rows:
                card = cards[row["id"]]
                self.assertFalse(card["symmetric"])
                for key in ("peaks", "returns"):
                    self.assertEqual(row[key], card[key])
                self.assertEqual((row["lower_sign"], row["upper_sign"]), (-1, 1))
                self.assertEqual(row["parent_closure"], (-1) ** row["returns"])
                lo, hi, w = (b(row[k]) for k in ("beta_lower", "beta_upper", "width"))
                self.assertTrue(14 < lo < b(card["beta"]) < hi < b("14.7"))
                self.assertTrue(w > 0 and (hi - lo).overlaps(w))
                self.assertTrue(w.rad() < b("1e-33") * w)


if __name__ == "__main__":
    unittest.main()
