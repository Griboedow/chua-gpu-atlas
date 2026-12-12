"""Independent consistency tests for the knot selector and its decimal data."""

import json
import unittest

from bounds import MIN_RETURNS, enclosures
from design import EXAMPLES, RESULTS, design, from_genus, from_knot, indices
from flint import arb as b
from flint import ctx
from launches import archive
from verify_width import closure, passage, prediction


class TestTorusWindows(unittest.TestCase):
    def test_inverse(self):
        for N in [*range(4, 202), 123456789012345678901]:
            p, q = indices(N)
            self.assertEqual(from_knot(q, p), (N, False))
            self.assertEqual(from_knot(-q, p), (N, True))
            self.assertEqual(from_genus((p - 1) * (-q - 1) // 2), N)
        for f, args in [
            (indices, [3]),
            (from_genus, [3]),
            (from_genus, [0]),
            (from_knot, [3, 11]),
            (from_knot, [1, 3]),
        ]:
            with self.assertRaises(ValueError):
                f(*args)

    def test_mirror(self):
        m, r = design(35, True), design(35)
        self.assertEqual(m["torus"], [17, 35])
        self.assertEqual((m["peaks"], m["genus"], m["switches"]), (175, 272, 280))
        self.assertEqual(m["launch"]["x"], -1)
        self.assertEqual(m["launch"]["yz_radius"], "1e-27")
        self.assertEqual(m["launch"]["beta"], r["launch"]["beta"])
        with ctx.workdps(110):
            for a in "xyz":
                self.assertTrue(b(m["launch"][a]).overlaps(-b(r["launch"][a])))

    def test_no_guess_as_setting(self):
        v = design(1234)
        self.assertIn("prediction", v)
        self.assertNotIn("window", v)
        self.assertNotIn("launch", v)
        with self.assertRaises(ValueError):
            enclosures(MIN_RETURNS - 1)

    def test_enclosures(self):
        finite = json.loads((RESULTS / "chua-torus-windows/windows.json").read_text())
        long = json.loads((RESULTS / "chua-torus-width/launches.json").read_text())
        self.assertEqual(long, archive(long["extra"]))
        self.assertEqual([r["N"] for r in finite], list(range(4, 62)))
        self.assertEqual(tuple(r["N"] for r in long["extra"]), EXAMPLES)
        with ctx.workdps(280):
            for r in finite + long["extra"]:
                N = r["N"]
                lo, hi, w = (b(r[k]) for k in ("beta_lower", "beta_upper", "width"))
                c, d = (b(r[k]) for k in ("center_beta", "center_radius"))
                self.assertTrue(lo < b(r["beta"]) < hi and lo < c - d < c + d < hi)
                self.assertTrue(w > 0 and w.overlaps(hi - lo))
                if N >= MIN_RETURNS:
                    off, window, width = enclosures(N)
                    self.assertTrue(window.contains(lo) and window.contains(hi))
                    self.assertTrue(off * (-1) ** N > 0 and width.overlaps(w))
                    if N <= 61:
                        self.assertTrue(width.contains(b(finite[N - 4]["width"])))
                    if N in (47, 48):
                        exact = finite[N - 4]
                        self.assertTrue(lo.overlaps(b(exact["beta_lower"])))
                        self.assertTrue(hi.overlaps(b(exact["beta_upper"])))

    def test_uniform_inequalities(self):
        with ctx.workdps(90):
            passage()
            closure()
            prediction()


if __name__ == "__main__":
    unittest.main()
