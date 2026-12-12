"""Marker calibration at arbitrary tile counts, lengths and both lag parities."""

from unittest import TestCase, main

from codes import reversals
from marker import check, composition_count, decode, encode


def compositions(n):
    if n == 0:
        yield ""
    for width in (2, 3):
        if width <= n:
            for tail in compositions(n - width):
                yield str(width - 2) + tail


class MarkerTests(TestCase):
    def test_complete_compositions(self):
        for n in range(13):
            strings = list(compositions(n))
            self.assertEqual(len(strings), composition_count(n))
            for padding in range(4):
                for bits in strings:
                    case = check(bits, padding)
                    self.assertEqual(case["data_length"], n)
                    self.assertEqual(case["d"], 4 * (413 + n) + 5 + padding)
                    self.assertEqual(case["S"], case["p"] + 1)
                    self.assertEqual(case["T"], case["u"] + 1 + padding)
                    self.assertEqual(case["recovered"], bits)

    def test_full_lag_interval(self):
        # Each candidate has the same length and the same available lags.
        # Differences over that full interval must distinguish every candidate,
        # even though some candidates have more tiles than others.
        seen = set()
        for bits in compositions(13):
            word = encode(bits, 1)
            self.assertEqual(len(word), 1710)
            values = {k: reversals(word, k) // 2 for k in range(430, 450)}
            self.assertEqual(decode(1710, values.__getitem__), bits)
            self.assertEqual(decode(1710, lambda k, v=values: 777 - v[k]), bits)
            reference = (values[444], values[449])
            seen.add(tuple(abs(v - reference[k % 2]) for k, v in values.items()))
        self.assertEqual(len(seen), 16)

    def test_two_calibrators(self):
        example = check("10110", 1)
        self.assertEqual(example["lags"], [449, 444, 442, 439, 437, 434, 431])
        self.assertEqual(example["w"], [550, 550, 551, 550, 551, 551, 550])
        self.assertNotEqual(*check("1", 0)["w"][:2])

    def test_extended_prefix(self):
        for G, H in [(301, 100), (300, 101), (335, 127), (360, 500)]:
            for padding in range(4):
                case = check("001110101", padding, G, H)
                table = dict(zip(case["lags"], case["w"], strict=True))
                self.assertEqual(decode(case["d"], lambda k, t=table: 11 - t[k], G, H),
                                 "001110101")

    def test_long_payload(self):
        case = check("00001011" * 25, 3)
        self.assertGreater(case["data_length"], case["G"] + case["H"])

    def test_invalid_inputs(self):
        for bad in [("2",), ("1", -1), ("1", 4), ("1", 1, 299), ("1", 1, 300, 99)]:
            with self.assertRaises(ValueError):
                encode(*bad)
        with self.assertRaises(ValueError):
            decode(1, lambda k: 0)
        with self.assertRaises(ValueError):
            decode(1710, lambda k: 2 * k)
        with self.assertRaises(ValueError):
            decode(1710, lambda k: 0)
        with self.assertRaises(ValueError):
            composition_count(-1)


if __name__ == "__main__":
    main()
