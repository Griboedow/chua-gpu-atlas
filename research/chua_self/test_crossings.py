import random
import unittest

from crossings import P, equations, events, lift, records, signature, sparse
from flint import nmod_mat


class LiftTests(unittest.TestCase):
    def test_pivots(self):
        self.assertTrue(all(P % d for d in range(2, 1001)))
        rng = random.Random(12)
        for n in range(1, 21):
            for _ in range(15):
                entries = [
                    [rng.randrange(P) if rng.random() < 0.3 else 0 for _ in range(n)]
                    for _ in range(n)
                ]
                rows = [{j: c for j, c in enumerate(r) if c} for r in entries]
                self.assertEqual(sparse(rows), int(nmod_mat(entries, P).det()))

    def test_phase_and_local_moves(self):
        R, L = ("R", 0), ("L", 0)
        base = [R, L, R, L]
        # On the two lifts, arcs two marks apart meet over the same base point.
        for sign in (-1, 1):
            for kink in [[("o", 0), (sign, 0)], [(sign, 0), ("o", 0)]]:
                self.assertEqual(
                    signature(kink + base, "RLRL"), signature(base, "RLRL")
                )
            for k in (0, 1):
                pair = [("o", 0), ("o", 1), R, L, (sign, k), (-sign, 1 - k), R, L]
                self.assertEqual(signature(pair, "RLRL"), signature(base, "RLRL"))
        before = [("o", 0), R, L, (1, 0), R, L]
        after = [R, ("o", 0), L, R, (1, 0), L]
        target = signature(before, "RLRL")
        self.assertEqual(signature(after, "RLRL"), target)
        for i in range(len(before)):
            self.assertEqual(signature(before[i:] + before[:i], "LRLR"), target)
        rows = lift(before, [0, 2])
        matrix = equations(rows, {0: 2, 2: 11}, 2, 3)
        dense = [[r.get(j, 0) for j in range(len(matrix))] for r in matrix]
        self.assertEqual(sparse(matrix), int(nmod_mat(dense, P).det()))

    def test_reject(self):
        with self.assertRaisesRegex(ValueError, "puncture"):
            events([(0, 0, 0), (2, 0, 1), (2, 1, 1)], 1)
        with self.assertRaisesRegex(ValueError, "wrong cyclic word"):
            signature([("L", 0)], "LR")

    def test_data(self):
        values = records("chua-self/ratios.json")
        self.assertEqual((len(values), len(set(values.values()))), (156, 49))
        for r in records("chua-global/aliases.json"):
            if r["card"] in values:
                self.assertEqual(values[r["card"]], values[r["word"]])
        self.assertEqual(values["S08_CRLLLLLLL"], 396659)
        self.assertEqual(values["S08_CRLLLLRRL"], 520103)
