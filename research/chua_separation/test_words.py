"""Small geometry checks and regressions for the published separation counts."""

import json
import unittest

from summary import classes
from words import ROOT, b, crossing, error, invert, link, mat, mirror, reduce, separate


def polygon(vertices):
    return [(p, q, 0) for p, q in zip(vertices, vertices[1:] + vertices[:1])]


class Geometry(unittest.TestCase):
    def test_free_conjugacy(self):
        self.assertEqual(reduce("LrRl"), "")
        self.assertEqual(reduce("LRRLRl"), "LRRR")
        self.assertEqual(reduce("RLrl"), "LrlR")
        self.assertEqual(mirror(mirror("LLRrllR")), "LLRrllR")
        self.assertEqual(mirror("LLRRLR"), "LLRLRR")

    def test_guards(self):
        with self.assertRaises(ValueError):
            crossing((0, 0, 1), (3, 0, 1), (1, 0, 2), (1, 1, 2))
        A = ((0, 0, 0), (5, 5, 0))
        B = ((0, 0, 1), (5, 5, 1))
        self.assertTrue(separate(A, B, 0))
        self.assertFalse(separate(A, B, 1))
        Z = mat(3, 1, [b(1, 1), b(1, 3), b(1, 2)])
        self.assertGreaterEqual(error(Z, (0, 0, 0)), 4)

    def test_hopf(self):
        cap = polygon([(95, -5, 0), (105, -5, 0), (105, 5, 0), (95, 5, 0)])
        C = [(100, 0, 2), (110, 0, 2), (110, 0, -2), (100, 0, -2)]
        for view in (0, 1, -1):
            self.assertEqual(link(polygon(C), cap, view), "R")
            self.assertEqual(link(invert(polygon(C)), cap, view), "L")
            self.assertEqual(link(polygon(C[::-1]), cap, view), "r")


class Results(unittest.TestCase):
    def test_records(self):
        table = json.loads((ROOT / "results/chua-separation/words.json").read_text())
        data = json.loads((ROOT / "results/chua-design/index.json").read_text())
        self.assertEqual(set(table), {r["id"] for r in data})
        for row in data:
            t = table[row["id"]]
            w = t["word"]
            self.assertEqual(t["symmetric"], row["symmetric"])
            self.assertEqual(reduce(w), w)
            self.assertEqual(t["outward"], w)
            self.assertEqual(t["J"], len(t["outward"]))
            self.assertTrue(3 <= t["J"] <= 210)
            self.assertEqual(w.count("L") - w.count("l"), t["left"])
            self.assertEqual(w.count("R") - w.count("r"), t["right"])
        peaks = [table[r["id"]] for r in data if r["source"] == "peak"]
        self.assertEqual(classes(peaks, True)["word"], 115)
        self.assertEqual(classes(table.values(), False)["jones"], 283)
        self.assertEqual(classes(table.values(), True)["jones"], 193)
        self.assertEqual(sum(bool(t["coefficients"]) for t in table.values()), 75)
        partner = table["S08_CRLRRRLRLR"]
        self.assertEqual(partner["coefficients_from"], "A04")
        self.assertEqual(
            partner["coefficients"],
            [[-k, v] for k, v in reversed(table["A04"]["coefficients"])],
        )
        self.assertEqual(table["E09"]["word"], "L" * 5 + "R" * 5)
        self.assertEqual(table["A01"]["word"], table["A04"]["word"])
        self.assertNotEqual(table["A01"]["coefficients"], table["A04"]["coefficients"])


if __name__ == "__main__":
    unittest.main()
