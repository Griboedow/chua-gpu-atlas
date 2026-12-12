"""Small independent checks. Run the scripts to reproduce all 58 windows."""

import itertools
import json
import sys
import unittest
from decimal import Decimal as D
from decimal import localcontext
from math import floor

import verify_torus as vt
from flint import arb as b
from flint import ctx
from seeds import extend, initial
from window_index import enclosure

RESULTS = vt.ROOT / "results/chua-torus-windows"
ROWS = json.loads((RESULTS / "windows.json").read_text())
sys.path.insert(0, str(vt.ROOT / "research/chua_torus_width"))
from bounds import BETA, DISTANCE, EXCURSION, LAMBDA, WIDTH, enclosures
from identify import estimate, identify


class TestSolver(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.row = initial(4)

    def test_derivatives(self):
        # Include the dependency of the left eigenvectors on beta and check
        # the closing seam with both signs of the prescribed multiplier.
        with ctx.workdps(90):
            X = vt.guess(self.row)
            V = [b(i % 7 - 3) / 5 for i in range(len(X))]
            h = b("1e-18")
            for mark in (1, -1):
                _, J, jacdot = vt.system(X, mark, V)
                vals = [
                    vt.system([x + t * v for x, v in zip(X, V)], mark) for t in (h, -h)
                ]
                (fp, jp, _), (fm, jm, _) = vals
                for i, d in enumerate(jacdot):
                    if mark == 1:
                        derivative = sum(x * V[j] for j, x in J[i].items())
                        self.assertLess(
                            abs(derivative - (fp[i] - fm[i]) / (2 * h)), b("1e-31")
                        )
                    for j, entry in d.items():
                        delta = (jp[i][j] - jm[i][j]) / (2 * h)
                        self.assertLess(abs(delta - entry), b("1e-31"))

    def test_bordered_system(self):
        with ctx.workdps(90):
            X = vt.guess(self.row)
            n = len(X) - 1
            V = [b(i % 7 - 3) for i in range(n + 1)]
            for mark in (-1, 1):
                _, J, _ = vt.system(X, mark)
                rhs = [sum(x * V[j] for j, x in row.items()) for row in J]
                for phase in (n - 1, n):
                    A = vt.linear(J, rhs + [V[phase]], phase)
                    self.assertTrue(
                        all(
                            y.contains(x) and y.rad() < b("1e-60")
                            for x, y in zip(V, A, strict=True)
                        )
                    )

    def test_first_and_extended_cases(self):
        with ctx.workdps(110):
            self.assertEqual(vt.details(self.row, 4), ROWS[0])
            self.assertEqual(vt.details(extend(initial(10), 12), 12), ROWS[8])

    def test_wrong_switch_plane(self):
        bad = self.row["states"].copy()
        bad[0] = [-1, *bad[0][1:]]
        with self.assertRaises(AssertionError):
            vt.marker(dict(self.row, states=bad))


class TestRecords(unittest.TestCase):
    def test_windows(self):
        self.assertEqual([r["N"] for r in ROWS], list(range(4, 62)))
        with localcontext() as c:
            c.prec = 200
            for r in ROWS:
                N = r["N"]
                self.assertEqual(r["id"], "S08_" + vt.code(N))
                self.assertEqual(r["peaks"], 5 * N)
                self.assertEqual((r["x"], r["lower_sign"], r["upper_sign"]), (1, -1, 1))
                self.assertGreater(D(r["state_radius"]), 0)
                l, L = enclosure(r["beta_lower"])
                h, H = enclosure(r["beta_upper"])
                w, W = enclosure(r["width"])
                self.assertTrue(0 < w <= H - l and h - L <= W)
                self.assertTrue(L < D(r["beta"]) < h)
                center, rad = D(r["center_beta"]), D(r["center_radius"])
                self.assertTrue(L < center - rad < center + rad < h)
                self.assertTrue(L < D(r["short_beta"]) < h)
                scale = 10 ** (r["min_places"] - 1)
                self.assertGreaterEqual(floor(l * scale) + 1, H * scale)
                # In [8,16) the binary64 grid has step 2^-49.
                self.assertEqual(r["binary64_inside"], floor(L * 2**49) + 1 < h * 2**49)
                self.assertEqual(r["binary64_inside"], floor(l * 2**49) + 1 < H * 2**49)

    def test_saddle_overlap(self):
        tail = json.loads((RESULTS / "tail.json").read_text())
        self.assertEqual([p["N"] for p in tail], list(range(47, 62)))
        with ctx.workdps(90):
            for p in tail:
                self.assertLess(abs(b(p["X_minus_a0"])), b("1.8e-17"))
                self.assertLess(abs(b(p["v"])), b("1.4e-13"))
                self.assertLess(abs(b(p["Y"])), b("1.1e-11"))

    def test_precision_cutoffs(self):
        # All windows lie in [8,16), where a p-bit significand gives
        # exactly the multiples of 2**(4-p). Compare both endpoint bounds.
        with localcontext() as c:
            c.prec = 200
            for bits, last in ((11, 3), (24, 9), (53, 26), (64, 34)):
                scale = 2 ** (bits - 4)
                for r in ROWS:
                    l, L = enclosure(r["beta_lower"])
                    h, H = enclosure(r["beta_upper"])
                    fits = r["N"] <= last
                    self.assertEqual(floor(L * scale) + 1 < h * scale, fits)
                    self.assertEqual(floor(l * scale) + 1 < H * scale, fits)
            self.assertEqual(
                [r["N"] for r in ROWS if r["min_places"] <= 20], [*range(4, 39), 41]
            )

        # Excluding the two finest grids rules out all their subgrids.
        with ctx.workdps(145):
            self.assertGreater(b(LAMBDA, "8e-99"), 1)
            for scale in (2**60, 10**20):
                for N in range(62, 77):
                    _, location, _ = enclosures(N)
                    self.assertFalse((location * scale).contains_integer())
                offset, _, _ = enclosures(77)
                tail = b(BETA, "5e-102") + b(0, abs(offset))
                self.assertFalse((tail * scale).contains_integer())

    def test_width_order(self):
        with ctx.workdps(100):
            for prev, curr in itertools.pairwise(ROWS):
                sign = 1 if curr["N"] == 6 else -1
                self.assertGreater(sign * (b(curr["width"]) - b(prev["width"])), 0)
            self.assertLess(
                b(WIDTH[1]) / (b(WIDTH[0]) * b(LAMBDA, "8e-99") ** 2), b(".337")
            )

    def test_inverse_formula(self):
        with ctx.workdps(145):
            for r in ROWS:
                N = r["N"]
                whole = b(r["beta_lower"]).union(b(r["beta_upper"]))
                offset = whole - b(BETA, "5e-102")
                self.assertGreater((-1) ** N * offset, 0)
                x = estimate(abs(offset))
                if N == 4:
                    self.assertTrue(b("2.873") < x < b("3.865"))
                else:
                    self.assertLess(abs(x - N), b(".335"))
            # The factor lambda**(22-N) cancels analytically.
            coefficient = b(DISTANCE[0]).union(b(DISTANCE[1]))
            self.assertLess(abs(estimate(coefficient) - EXCURSION), b(".000127"))

    def test_parameter_lookup(self):
        for r in ROWS:
            answer = identify(r["beta"])
            self.assertEqual((answer["status"], answer["N"]), ("strict", r["N"]))
        self.assertEqual(identify("14.3079155716858678")["status"], "outside")
        query = identify("14.307915571706431249411973823032111788520068267")
        self.assertIn(query["status"], ("candidate", "strict"))
        self.assertEqual(query.get("candidate_N", query.get("N")), 66)
        unresolved = identify(BETA)
        self.assertEqual(unresolved["status"], "unresolved")
        self.assertGreaterEqual(unresolved["excluded_through"], 417)


if __name__ == "__main__":
    unittest.main()
