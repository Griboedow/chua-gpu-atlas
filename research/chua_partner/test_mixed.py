"""Quick checks on marked partner crossings and the complete asymmetric sample."""

import json
import unittest
from collections import Counter
from itertools import combinations, product

from mixed import ROOT, crossing, labels, normalize, representative


def read(name):
    return json.loads((ROOT / "results" / name).read_text())


def rotate(w):
    return min(w[i:] + w[:i] for i in range(len(w)))


def invert(w):
    return rotate(w.translate(str.maketrans("LR", "RL")))


class CrossingChecks(unittest.TestCase):
    def test_slide_graph(self):
        for n in range(1, 7):
            for word in map("".join, product("LR", repeat=n)):
                # For a path, reduction stops at its first pair. For a cycle,
                # the representative has its first coordinate equal to zero.
                groups = {(i, j): {(i, j)} for i, j in product(range(n), repeat=2)}
                for (i, j), group in groups.items():
                    if word[i] != word[j]:
                        component = group | groups[(i + 1) % n, (j + 1) % n]
                        for item in component:
                            groups[item] = component
                for i, j in product(range(n), repeat=2):
                    a, b = representative(i, j, word)
                    self.assertTrue(a == 0 or word[a - 1] == word[b - 1])
                    self.assertEqual((b - a) % n, (j - i) % n)
                    self.assertIn((a, b), groups[i, j])
                    for u, v in groups[i, j]:
                        self.assertEqual((a, b), representative(u, v, word))

    def test_normalization(self):
        word = "RLLRRLLR"
        events = Counter({(0, 0, 2): 5, (0, 1, 3): -3, (1, 4, 1): 3})
        out = normalize(word, events)
        self.assertEqual(out, normalize(word, {(0, 0, 2): 2, (1, 4, 1): 3}))
        for k in range(len(word)):
            changed = {(s, i - k, j - k): c for (s, i, j), c in events.items()}
            self.assertEqual(out, normalize(word[k:] + word[:k], changed))
        inv = {(1 - s, i, j): c for (s, i, j), c in events.items()}
        self.assertEqual(
            out[::-1], normalize(word.translate(str.maketrans("LR", "RL")), inv)
        )

    def test_orientation(self):
        marks = [(0, None), (0, None), (2, None), (2, None)]
        for z, k in ((3, 0), (-3, 1)):
            events = Counter()
            vertices = [(-3, 0, z), (1, 0, z), (0, 2, 0), (0, -3, 0)]
            crossing(vertices, 0, 2, marks, events)
            self.assertEqual(events, {(k, 0, 2): 1, (k, 2, 0): -1})
            vertices[0] = (0, 0, z)
            with self.assertRaises(ArithmeticError):
                crossing(vertices, 0, 2, marks, events)


class SampleChecks(unittest.TestCase):
    def test_examples(self):
        rows = read("chua-separation/words.json")
        results = read("chua-partner/partner.json")
        for key, turns, expected in (
            ("A01", 5, [0, 1]),
            ("S08_CRLLLLLLLL", 5, [-1, -1]),
            ("A02", 4, [-1, -2]),
        ):
            self.assertEqual(rows[key]["outward"], "LLRR" * turns)
            self.assertEqual(rows[key]["coefficients"], [[0, 1]])
            entries = [
                {(i, j): c for i, j, c in table}.get((0, 6), 0)
                for table in results[key]["signs"]
            ]
            self.assertEqual(entries, expected)

    def test_classification(self):
        rows = read("chua-separation/words.json")
        words = {k: v["outward"] for k, v in rows.items() if not v["symmetric"]}
        results = read("chua-partner/partner.json")
        self.assertEqual((len(words), len(results)), (337, 264))
        self.assertTrue(results.keys() <= words.keys())
        signatures = {}
        for k, r in results.items():
            pos, neg = r["signs"]
            for table in (pos, neg):
                self.assertEqual(table, sorted(table))
                self.assertEqual(len(table), len({(i, j) for i, j, _ in table}))
                self.assertTrue(
                    all(
                        c and 0 <= i < len(words[k]) and 0 <= j < len(words[k])
                        for i, j, c in table
                    )
                )
                self.assertEqual(sum(c for _, _, c in table), 0)
            signatures[k] = (json.dumps(pos), json.dumps(neg))
        # Never use the absence of a stored signature to infer separation.
        groups = Counter(min(labels(w)) for w in words.values())
        self.assertEqual(len(groups), 103)
        self.assertEqual(sum(g * (g - 1) // 2 for g in groups.values()), 4370)
        self.assertEqual(sum(w == invert(w) for w in words.values()), 259)
        for k in words.keys() - results.keys():
            w = words[k]
            self.assertEqual(groups[min(labels(w))], 1)
            self.assertNotEqual(w, invert(w))
        direct, inverse = {}, {}
        for k, w in words.items():
            pair = signatures.get(k, ())
            direct[k] = (w, pair)
            inverse[k] = (invert(w), pair[::-1])
            self.assertNotEqual(direct[k], inverse[k])
        self.assertEqual(len(set(direct.values()) | set(inverse.values())), 656)
        self.assertEqual(len({min(direct[k], inverse[k]) for k in words}), 328)
        equality = {}
        for a, b in combinations(words, 2):
            if direct[a] == direct[b]:
                equality[frozenset((a, b))] = 1
            if direct[a] == inverse[b]:
                equality[frozenset((a, b))] = -1
        matches = {}
        for path, left, right in (
            ("chua-global/aliases.json", "card", "word"),
            ("chua-join/paths.json", "a", "b"),
        ):
            for r in read(path):
                if r[left] in words:
                    matches[frozenset((r[left], r[right]))] = r["sign"]
        self.assertEqual(equality, matches)
        self.assertEqual(Counter(equality.values()), {1: 6, -1: 3})


if __name__ == "__main__":
    unittest.main()
