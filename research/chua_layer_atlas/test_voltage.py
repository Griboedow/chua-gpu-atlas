"""Small regressions for rank-only prediction, including handedness."""

import sys
import unittest
from pathlib import Path

from voltage import encode, predict_pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from knots import analyze
from spherogram import Link


def name(word):
    return analyze(Link(predict_pd(word)))["knot"]


class VoltageTest(unittest.TestCase):
    def test_circle(self):
        word = encode([-1, 1], {0: [(1, 2), (0, 2)]})
        self.assertEqual(word, {"extrema": [0, 1], "cuts": [[1, [0], [1]]]})
        self.assertEqual(predict_pd(word), [])

    def test_bad_data(self):
        with self.assertRaises(ValueError):
            encode([0, 2, -1, 1], {0.5: [(0, 1), (2, 1), (1, 3), (3, 4)]})
        with self.assertRaises(ValueError):
            predict_pd({"extrema": [1, 0], "cuts": [[1, [0], [1]]]})
        with self.assertRaises(ValueError):
            predict_pd({"extrema": [1, 1], "cuts": []})

    def test_sections_matter(self):
        word = E12
        self.assertEqual(name(word), "T(2,-5) # T(2,5)")
        self.assertEqual(name(dict(word, cuts=[])), "T(2,-3) # T(2,3)")

    def test_handedness(self):
        self.assertEqual(name(K8), "T(2,5)")
        mirror = {
            "extrema": [15 - r for r in K8["extrema"]],
            "cuts": [[16 - n, m, p] for n, p, m in reversed(K8["cuts"])],
        }
        self.assertEqual(name(mirror), "T(2,-5)")

    def test_mixed_sum(self):
        self.assertEqual(name(K14), "T(2,5) # T(3,-5)")


E12 = {
    "extrema": [17, 3, 6, 1, 9, 4, 5, 2, 7, 0, 14, 11, 16, 8, 13, 12, 15, 10],
    "cuts": [
        [6, [1, 7, 3, 9], [2, 0, 8, 4]],
        [9, [13, 3, 9], [4, 12, 0]],
        [12, [11, 9, 17, 13], [10, 16, 12, 0]],
    ],
}
K8 = {
    "extrema": [15, 3, 6, 1, 9, 4, 5, 2, 7, 0, 10, 8, 13, 12, 14, 11],
    "cuts": [
        [5, [5, 1, 7, 3, 9], [6, 2, 0, 4, 8]],
        [8, [3, 9], [4, 0]],
        [12, [11, 15], [14, 0]],
    ],
}
K14 = {
    "extrema": [
        25,
        11,
        23,
        15,
        27,
        8,
        9,
        3,
        6,
        1,
        12,
        4,
        5,
        2,
        7,
        0,
        14,
        13,
        24,
        16,
        26,
        10,
        20,
        19,
        21,
        18,
        22,
        17,
    ],
    "cuts": [
        [6, [7, 13, 9, 15], [8, 6, 14, 10]],
        [12, [1, 9, 21, 15], [0, 10, 20, 4]],
        [18, [27, 19, 17, 21, 3, 1], [26, 18, 2, 0, 20, 4]],
    ],
}
