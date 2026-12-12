"""Direct checks of the count of distinct differences, including boundaries."""

import unittest
from itertools import product

from capacity import advance, counts, graph, unrank
from test_tiles import read


def measure(data):
    return read("RL" + data, 1, "CR" + "L"*12 + "R"*8)[2:]


class CapacityTests(unittest.TestCase):
    def test_orders(self):
        for cap in (2, 0):
            direct = {
                measure("".join(w)) for w in product("RL", repeat=9)
                if (not cap or "LLL" not in "".join(w))
            }
            self.assertEqual(len(direct), list(counts(*graph(cap), 9))[-1][0])
            for i, reading in enumerate(sorted(direct)):
                result, data = unrank(9, i, cap)
                self.assertEqual((result, measure(data)), (reading, reading))

    def test_replay(self):
        self.assertEqual(unrank(15, 500), ("110000001010100", "LLRLRLRLRLRRLRL"))
        with self.assertRaises(ValueError):
            unrank(15, 951)

    def test_long_blocks(self):
        self.assertGreater(list(counts(*graph(0), 1000))[-1][0], 2**765)
        bits, word = unrank(1000, 2**764, 0)
        self.assertEqual(measure(word), bits)
        long = "L"*80 + "R"*90
        self.assertEqual(measure(long + "RL" + long), measure(long) + measure(long + "RL" + long)[170:172] + measure(long))

    def test_capacity(self):
        for cap, size, number, lo in [(0, 12, 1388, 170152215), (2, 26, 951, 165079339)]:
            rows, final = graph(cap)
            self.assertEqual(len(rows), size)
            vectors = list(counts(rows, final, 15))
            self.assertGreater(min(vectors[10]), 0)
            self.assertEqual(vectors[15][0], number)
            v = list(counts(rows, [1]*size, 100))[-1]
            for a, b in zip(advance(rows, v), v, strict=True):
                self.assertLess(lo*b, 10**8*a)
                self.assertLess(10**8*a, (lo+1)*b)


if __name__ == "__main__":
    unittest.main()
