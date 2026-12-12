"""Independent checks for the variable-length tiles in TILES.md."""

from itertools import product
from unittest import TestCase, main

from codes import reversals
from marker import PREFIX, TRAILER


def tile(n):
    if n == 2:
        return "RL"
    if n == 3:
        return "RLL"
    for k in range(3):
        j, remainder = divmod(n - 6 - 4 * k, 3)
        if not remainder and j >= 0:
            return "RLL" + "RRL" * j + "RRLL" * k + "RRL"
    raise ValueError("Unavailable tile length")


def lengths(n):
    if n == 0:
        yield ()
    for width in range(2, n + 1):
        try:
            tile(width)
        except ValueError:
            continue
        for tail in lengths(n - width):
            yield width, *tail


def parse(signal):
    widths = []
    pos = 0
    while pos < len(signal):
        end = signal.index("0", pos)
        if signal[end + 1:end + 2] != ("0" if end == pos else "1"):
            raise ValueError("Incomplete or corrupt tile")
        width = end - pos + 2
        tile(width)
        widths.append(width)
        pos += width
    return tuple(widths)


def read(data, padding, A):
    P = A + PREFIX + data + TRAILER
    p = len(P)
    u = 2 * p + 1
    word = P + "R" * (p + 1) + "LL" + "R" * (u + 1 + padding)
    if len(word) != 4 * p + 5 + padding:
        raise ArithmeticError("Wrong length")

    def D(offset):
        return reversals(word, u - len(A) - offset)

    ref = (D(2), D(7))
    signal = []
    for i in range(len(PREFIX), p - len(A) - len(TRAILER)):
        value = D(i)
        diff = value - ref[i % 2]
        if value % 2 or diff not in (0, 2):
            raise ArithmeticError("Invalid signed difference")
        signal.append(str(diff // 2))
    return "".join(signal)


class TileTests(TestCase):
    def test_all_compositions(self):
        counts = []
        A = "CR" + "L" * 300 + "R" * 100
        for n in range(16):
            seen = set()
            for widths in lengths(n):
                data = "".join(map(tile, widths))
                expected = "".join("00" if w == 2 else "1" * (w - 2) + "01"
                                   for w in widths)
                for padding in range(4):
                    signal = read(data, padding, A)
                    self.assertEqual(signal, expected)
                    self.assertEqual(parse(signal), widths)
                self.assertNotIn(signal, seen)
                seen.add(signal)
            counts.append(len(seen))
        self.assertEqual(counts, [1, 0, 1, 1, 1, 2, 3, 3, 6, 8, 11, 17, 25, 34, 53, 75])

    def test_run_table(self):
        # Exhaust all transitions among the four short runs, even those
        # absent from the chosen tiles. Each block ends before the next R.
        A = "CR" + "L" * 301 + "RLLLRRLL" + "R" * 103
        rules = {"RL": ("00", "10"), "RLL": ("101", "111"),
                 "RRL": ("101", "111"), "RRLL": ("1111", "1111")}
        for middle in product(rules, repeat=3):
            runs = ("RL", *middle, "RL")
            expected = "".join(rules[a][b.startswith("RR")]
                               for a, b in zip(runs, runs[1:] + ("RL",), strict=True))
            self.assertEqual(read("".join(runs), 3, A), expected)

    def test_long_tiles_and_extra_prefix(self):
        A = "CR" + "L" * 310 + "R" + ("LRRRLL" * 11) + "R" * 101
        widths = (2, 3, 6, 10, 14, 17, 43, 72, 2)
        for padding in range(4):
            data = "".join(map(tile, widths))
            self.assertEqual(parse(read(data, padding, A)), widths)

    def test_missing_widths_and_malformed_signals(self):
        for n in [0, 1, 4, 5, 7, 8, 11]:
            with self.assertRaises(ValueError):
                tile(n)
        for signal in ["1", "01", "100", "1101", "000"]:
            with self.assertRaises(ValueError):
                parse(signal)


if __name__ == "__main__":
    main()
