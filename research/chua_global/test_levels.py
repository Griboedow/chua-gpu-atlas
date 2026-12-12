import json
import unittest
from collections import Counter
from itertools import combinations, islice

from catalog import compare, data, index, invert, mismatch, summary, supplementary_words
from flint import arb as b
from flint import arb_mat, ctx
from flow import Q, adaptive, exact_euler
from levels import attempt, cells, labels, norm
from tile_demo import example
from word import bounds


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
        payload = index()
        self.assertEqual(payload, data("chua-global/index.json"))
        rows = payload["words"]
        self.assertEqual(mismatch(rows["K25"], rows["K29"]), "word")
        self.assertEqual(mismatch(rows["A01"], rows["A04"]), "Jones")
        self.assertEqual(compare(rows, "E09", "E12"), "separate")
        for entry in data("chua-global/aliases.json"):
            x, y = rows[entry["card"]], rows[entry["word"]]
            self.assertIsNone(mismatch(x, y if entry["sign"] == 1 else invert(y)))
        self.assertEqual(summary(rows), data("chua-global/comparison.json"))

    def test_extended_pairs(self):
        rows = index()["words"]
        extra = supplementary_words()
        rows.update(extra)
        result = summary(rows)
        del result["beta_slice"]
        result["words"] = extra
        self.assertEqual(result, data("chua-global/extended.json"))
        self.assertEqual(result["up_to_inversion"]["undecided"], 0)
        self.assertEqual(result["up_to_inversion"]["min_components"], 517)
        self.assertEqual(result["with_all_partners"]["min_components"], 848)

    def test_connections_and_no_knot_assumption(self):
        rows = index()["words"]
        for a, second, reason in [
            ("E09", "E12", "barrier"),
            ("S03", "S05", "barrier"),
            ("S08_CRLLLLLLL", "S08_CRLLLLRRL", "ratio"),
            ("A01", "S08_CRLLLLLLLL", "mixed"),
        ]:
            self.assertEqual(mismatch(rows[a], rows[second]), reason)
            self.assertEqual(compare(rows, second, a), "separate")
        for r in data("chua-join/paths.json"):
            a, second = r["a"], r["b"]
            positive = r["sign"] == 1
            self.assertEqual(
                compare(rows, a, second),
                "connected" if positive else "connected after inversion",
            )
            self.assertEqual(
                compare(rows, second, a, False), "connected" if positive else "separate"
            )
        # A second classification using only words, symmetry, certified
        # partner crossings and isolating charts, with no knot inputs.
        for r in rows.values():
            r["coefficients"] = None
            r.pop("ratio", None)
        sym = {k: r for k, r in rows.items() if r["symmetric"]}
        pairs = Counter(compare(sym, a, second) for a, second in combinations(sym, 2))
        self.assertEqual(pairs, {"same cycle": 13, "connected": 2, "separate": 20085})
        result = summary(rows)
        self.assertEqual(result["unresolved_blocks"], [])
        for field, n in (
            ("up_to_inversion", 514),
            ("selected_members", 517),
            ("with_all_partners", 842),
        ):
            self.assertEqual(
                (result[field]["min_components"], result[field]["max_components"]),
                (n, n),
            )

    def test_cyclic_words(self):
        for w in ("L", "LL", "LR", "LRL", "LLRRLRR"):
            self.assertIn("excluded", bounds(w))
        self.assertEqual(bounds("RLLR"), bounds("ll rr"))
        for n in (1, 2, 7, 27, 125):
            answer = bounds("LLRR" * n)
            self.assertEqual(
                (answer["switches_min"], answer["switches_max"]), (8 * n, 8 * n)
            )
            self.assertTrue(answer["grazing_excluded"])
        for row in index()["words"].values():
            w = bounds(row["word"])
            self.assertNotIn("excluded", w)
            self.assertTrue(w["symmetry_compatible"] or not row["symmetric"])
        with self.assertRaises(ValueError):
            bounds("LxR")
