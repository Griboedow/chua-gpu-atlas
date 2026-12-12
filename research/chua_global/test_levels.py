import json
import unittest
from itertools import islice

from catalog import compare, data, invert, mismatch, summary
from flint import arb as b
from flint import arb_mat, ctx
from flow import Q, adaptive, exact_euler
from levels import attempt, cells, labels, norm
from tile_demo import example


class GraphChecks(unittest.TestCase):
    def test_corner_and_isolated(self):
        points = [(1, 0), (2, 1), (10, 0), (3, 2)]
        groups = labels(points)
        self.assertEqual(groups[(3, 2)], (1, 0))
        self.assertEqual(groups[(10, 0)], (10, 0))
        self.assertEqual(list(islice(cells([2**100, 2]), 3)), [(0, 0), (0, 1), (1, 0)])

    def test_norm_uses_upper_endpoint(self):
        M = arb_mat([[b(1)], [b(1, 2)]])
        self.assertGreaterEqual(norm(M), 3)

    def test_euler_against_affine(self):
        z = [
            Q(1, 3),
            Q(1, 5),
            Q(-1, 4),
            Q(9),
            Q(100, 7),
            Q(-9, 7),
            Q(18, 7),
            Q(1, 1000),
        ]
        with ctx.workprec(120):
            X, D = exact_euler(z, Q(1, 10**9), 25)
            w = [b(v) + b(1) / 10**9 for v in z]
            Y, H = adaptive(w[:3], w[3:7], w[7], 20)
            self.assertTrue(
                all(x.contains(y) for x, y in zip(X + D.entries(), Y + H.entries()))
            )

    def test_budget_and_equilibrium(self):
        low, high = Q(1, 4), Q(1, 2)
        self.assertEqual(
            attempt(low, high, 5, 10, limit=1)["status"], "budget exceeded"
        )
        tile = [[v, v] for v in [0, 0, 0, 9, 14, "-9/7", "18/7", 1]]
        proof = attempt(low, high, 5, 24, tile, rational=False)
        self.assertEqual(proof["active"], [])
        self.assertEqual(proof["scope"], "tile")
        self.assertEqual(attempt(low, high, 5, 1, tile)["status"], "unresolved")

    def test_anchor_replay(self):
        self.assertEqual(
            json.loads(json.dumps(example())), data("chua-global/tile.json")
        )

    def test_marked_masses(self):
        rows = data("chua-global/mass.json")
        words = data("chua-separation/words.json")
        self.assertEqual(len({r["id"] for r in rows}), 115)
        self.assertEqual(sum(r["outward"] for r in rows), 7298)
        with ctx.workdps(55):
            for row in rows:
                self.assertEqual(row["outward"], words[row["id"]]["J"])
                total = b(row["mass"])
                self.assertTrue(total.contains(1) and abs(total - 1) < b("1e-14"))

    def test_witnesses(self):
        rows = data("chua-separation/words.json")
        self.assertEqual(mismatch(rows["K25"], rows["K29"]), "word")
        self.assertEqual(mismatch(rows["A01"], rows["A04"]), "Jones")
        self.assertEqual(compare(rows, "E09", "E12"), "undecided")
        for entry in data("chua-global/aliases.json"):
            x, y = rows[entry["card"]], rows[entry["word"]]
            self.assertIsNone(mismatch(x, y if entry["sign"] == 1 else invert(y)))
        self.assertEqual(summary(rows), data("chua-global/comparison.json"))
