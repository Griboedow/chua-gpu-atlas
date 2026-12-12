"""Audit the two chart families and the double-root exclusion used for counts."""

import unittest
from math import prod

from global_counts import ROOT, b, ctx, exclude, settings

HERE = ROOT / "results/chua-classical"


class ClassicalTests(unittest.TestCase):
    def test_cells(self):
        rows = settings(HERE / "windows.json")
        full = settings(HERE / "full.json")
        self.assertEqual(len(rows), 251)
        self.assertEqual(rows.keys(), full.keys())
        self.assertEqual(sum(r["closure"] == 1 for r in rows.values()), 230)
        for tag in ("line", "full"):
            widths = settings(HERE / f"{tag}-widths.json")
            self.assertEqual(widths.keys(), rows.keys())
            for key, proof in widths.items():
                mesh = proof["mesh"]
                expected = (
                    full[key]["mesh"] if tag == "full" else [1, 1, 1, rows[key]["mesh"]]
                )
                self.assertEqual(mesh, expected)
                self.assertEqual(proof["cells"], prod(mesh) + 2 * prod(mesh[:-1]))
                self.assertEqual(proof["direction_plus"], -1)
                self.assertIn(proof["direction_minus"], (-1, 1))
                self.assertGreater(proof["plus_cells"], 0)
                self.assertGreater(proof["minus_cells"], 0)
                with ctx.workdps(55):
                    width = b(rows[key]["width"])
                    self.assertTrue(0 < width < b(proof["upper"]))

    def test_global_counts(self):
        counts = settings(HERE / "global-counts.json")
        arcs = settings(HERE / "counts.json") | settings(HERE / "windows.json")
        self.assertEqual(len(counts), 380)
        self.assertEqual(counts.keys(), arcs.keys())
        for key, row in counts.items():
            for kind in ("peaks", "returns"):
                self.assertEqual(row[kind], arcs[key][kind])
            self.assertGreater(row["checks"], 0)

    def test_double_root(self):
        # x(u) = exp(2d) - cos(d) - 2sin(d), d = u - t. This has x=x'=0 at t.
        # Both endpoint expansions of the synthetic flight must leave it unresolved.
        with ctx.workdps(60):
            t = b(1)
            sn, cs = (-t).sin_cos()
            e = (-2 * t).exp()
            start = (e - cs - 2 * sn, 2 * e + sn - 2 * cs, b(0))
            end = (b(0), b(0), b(5))
            with self.assertRaisesRegex(ArithmeticError, "unresolved double root"):
                exclude(b(1), b(0), b(0), (b(2), b(0), b(1)), start, end, t, 0)


if __name__ == "__main__":
    unittest.main()
