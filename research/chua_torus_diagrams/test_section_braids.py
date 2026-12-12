"""Regression tests for the finite witnesses and the cancellation argument."""

import itertools
import json
import unittest

from section_braids import (
    ROOT,
    action,
    blocks,
    braid,
    cancellation,
    flips,
    order,
    pairs_back,
    transfer,
    word,
)


class BraidTests(unittest.TestCase):
    def test_orders(self):
        rows = json.loads(
            (ROOT / "results/chua-torus-diagrams/braids.json").read_text()
        )
        self.assertEqual(list(range(4, 62)), [r["returns"] for r in rows])
        for r in rows:
            N = r["returns"]
            self.assertEqual(r["knot"], f"T({N // 2},-{N if N % 2 else N - 1})")
            out = braid(word(N), r["even_order"], r["odd_order"])
            self.assertEqual({k: r[k] for k in out}, out)
        self.assertEqual(next(r["returns"] for r in rows if r["odd_disagreements"]), 20)
        self.assertEqual(
            next(r["returns"] for r in rows if r["even_disagreements"]), 41
        )

    def test_window_and_polygon_mappings(self):
        folder = ROOT / "results/chua-torus-diagrams"
        windows = json.loads(
            (ROOT / "results/chua-torus-windows/windows.json").read_text()
        )
        rows = json.loads((folder / "braids.json").read_text())
        for orbit, record in zip(windows, rows, strict=True):
            N = record["returns"]
            self.assertEqual(
                (N, 5 * N, record["beta"]), (orbit["N"], orbit["peaks"], orbit["beta"])
            )
            self.assertEqual("S08_" + word(N), orbit["id"])
        for f in folder.glob("polygon-*.json"):
            polygon = json.loads(f.read_text())
            N = polygon["returns"]
            self.assertEqual(polygon["vertices"], 8 * N * polygon["samples"])
            for key in ("returns", "knot", "beta"):
                self.assertEqual(polygon[key], rows[N - 4][key])

    def test_all_eligible_small_orders(self):
        # Exhaust the 24^2 pairs of shuffles for the four-strand example.
        w = word(4)
        indices = order(w)
        E, O = [[i for i in indices if i % 2 == r] for r in (0, 1)]
        V = flips(E, [i - 1 for i in O])
        positive = 0
        for e, o in itertools.product(
            itertools.permutations(E), itertools.permutations(O)
        ):
            P, Q = flips(E, e), flips(O, o)
            if P & V or pairs_back(Q, 8) - P - V or pairs_back(P, 8) - Q:
                continue
            positive += 1
            r = braid(w, list(e), list(o))
            actual = transfer(e, [i - 1 for i in o], 1) + transfer(
                o, [(i - 1) % 8 for i in e], -1
            )
            conjugator = transfer(e, E, 1)
            right, left = blocks(w)
            self.assertEqual(
                action(actual + conjugator, 4), action(conjugator + right + left, 4)
            )
            self.assertEqual(r["positive_crossings"], len(P) + len(V) - len(Q))
        self.assertGreater(positive, 1)

    def test_improper_order_changes(self):
        w = word(4)
        e, o = [[i for i in order(w) if i % 2 == r] for r in (0, 1)]
        self.assertRaises(AssertionError, cancellation, e, o, e[::-1], o)
        self.assertRaises(AssertionError, cancellation, e, o, e, o[::-1])
        self.assertRaises(AssertionError, flips, e, e[:1] * len(e))
        self.assertRaises(ValueError, word, 3)


if __name__ == "__main__":
    unittest.main()
