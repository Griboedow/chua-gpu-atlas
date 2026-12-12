"""Independent combinatorial checks of the relative linking construction."""

from functools import cmp_to_key
from itertools import product
from unittest import TestCase, main

from codes import Code, check, decode, reversals


def ranks(word):
    """Sort all cyclic shifts directly, independent of the lag recurrence."""
    n = len(word)
    letters = {"R": -1, "C": 0, "L": 1}

    def compare(i, j):
        if i == j:
            return 0
        sign = 1
        for step in range(n):
            a = letters[word[(i + step) % n]]
            b = letters[word[(j + step) % n]]
            if a != b:
                return sign * (a - b)
            sign *= a
        raise ArithmeticError("Two cyclic shifts agree")

    result = [None] * n
    for rank, position in enumerate(sorted(range(n), key=cmp_to_key(compare))):
        result[position] = rank
    return result


class CodingTests(TestCase):
    def test_direct_sort(self):
        for bits, h, padding in [("0", 1, 0), ("1", 1, 71), ("10110", 2, 1)]:
            case = Code(bits, h, padding)
            r = ranks(case.word())
            self.assertEqual(r[1], 0)
            for k, expected in zip(case.lags(), case.formula(), strict=True):
                signs = [r[i] < r[(i + k) % len(r)] for i in range(len(r))]
                actual = sum(a != b for a, b in zip(signs, signs[1:] + signs[:1]))
                self.assertEqual(actual, expected)
                self.assertEqual(reversals(case.word(), case.d - k), expected)

    def test_exhaustive_bits(self):
        for h in (1, 2, 5):
            for padding in (0, 1, 70, 71):
                seen = set()
                for bits in product("01", repeat=5):
                    case = Code("".join(bits), h, padding)
                    w = check(case)["w"]
                    seen.add(tuple(abs(v - w[-1]) for v in w))
                    self.assertEqual(decode([101 - x for x in w], h), case.bits)
                self.assertEqual(len(seen), 32)

    def test_all_padding_lengths(self):
        for padding in range(72):
            case = Code("10", 1, padding)
            self.assertEqual(case.d, 381 + padding)
            self.assertEqual(len(case.word()), case.d)
            self.assertGreater(5 * case.T, case.d)
            check(case)

    def test_long_runs(self):
        self.assertEqual(check(Code("101101011001"))["G"], 300)
        self.assertEqual(
            check(Code("10110", 2, 1))["w"], [327, 327, 328, 327, 326, 326]
        )

    def test_malformed_input(self):
        for values in (("", 1, 0), ("112", 1, 0), ("1", 0, 0), ("0", 1, 72)):
            with self.assertRaises(ValueError):
                Code(*values)
        with self.assertRaises(ValueError):
            decode([0, 2], 1)
        with self.assertRaises(ValueError):
            reversals("CRCR", 1)


if __name__ == "__main__":
    main()
