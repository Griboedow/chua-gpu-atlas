"""Encode a binary string in cyclic order reversals and recover it from the counts."""

import argparse
import json
from dataclasses import dataclass
from operator import index

BLOCKS = ("RLRLRL", "RLLRLL")


@dataclass(frozen=True)
class Code:
    bits: str
    h: int = 50
    padding: int = 0

    def __post_init__(self):
        if not self.bits or set(self.bits) - {"0", "1"}:
            raise ValueError("Provide at least one binary digit")
        if index(self.h) < 1 or not 0 <= index(self.padding) < 72:
            raise ValueError("Use h >= 1 and 0 <= padding < 72")

    @property
    def G(self):
        return 6 * self.h

    @property
    def M(self):
        return 6 * (len(self.bits) + self.h + 2)

    @property
    def H(self):
        return 8 * self.M + self.G + self.padding

    @property
    def T(self):
        return 3 * self.M + self.G + 1

    @property
    def d(self):
        return 12 * self.M + 3 * self.G + 3 + self.padding

    def word(self):
        digits = "0" + self.bits + "0" * (self.h + 1)
        w = "".join(BLOCKS[int(bit)] for bit in digits)
        return "CR" + "L" * self.G + "R" * self.H + w + "R" * self.T

    def lags(self):
        return [self.H + self.G + 6 * (i + 1) for i in range(len(self.bits) + 1)]

    def formula(self):
        """Return D(k) according to the moving bit sum."""
        c = self.d - 2 * self.G + (self.H % 2 == 0) - 4 * self.bits.count("1")
        s = 0
        out = [c]
        for i in reversed(range(len(self.bits))):
            s += int(self.bits[i])
            if i + self.h < len(self.bits):
                s -= int(self.bits[i + self.h])
            out.append(c + 2 * s)
        return out[::-1]


def reversals(word, k):
    """Count D(k) in linear time by comparing the two shifts from the end."""
    d = len(word)
    k = index(k)
    if not 0 < k < d:
        raise ValueError("A lag must be between 1 and d-1")
    if word[0] != "C" or set(word[1:]) - {"L", "R"}:
        raise ValueError("Expect one initial C followed by L and R letters")
    # At i = d the first letter C already decides the comparison.
    greater = word[k] == "R"
    flips = 0
    for i in range(d - 1, -1, -1):
        a, b = word[i], word[(i + k) % d]
        if a == b:
            current = greater ^ (a == "R")
        else:
            current = "RCL".index(a) > "RCL".index(b)
        flips += current != greater
        greater = current
    return flips


def decode(linking, h):
    """Read the digits from w(k), allowing reflection and a common framing."""
    if len(linking) < 2 or index(h) < 1:
        raise ValueError("Need at least two linking numbers and positive h")
    sums = [abs(index(x) - index(linking[-1])) for x in linking]
    m = len(sums) - 1
    bits = [0] * m
    for i in reversed(range(m)):
        bits[i] = sums[i] - sums[i + 1] + (bits[i + h] if i + h < m else 0)
        if bits[i] not in (0, 1):
            raise ValueError("Inconsistent linking differences")
    return "".join(map(str, bits))


def check(case):
    word = case.word()
    observed = [reversals(word, k) for k in case.lags()]
    if observed != case.formula() or any(v % 2 for v in observed):
        raise ArithmeticError("Reversal counts disagree with the formula")
    w = [v // 2 for v in observed]
    digits = decode(w, case.h)
    if digits != case.bits:
        raise ArithmeticError("Linking differences did not recover the input")
    return {
        "input": case.bits,
        "d": case.d,
        "G": case.G,
        "M": case.M,
        "H": case.H,
        "T": case.T,
        "lags": case.lags(),
        "reversals": observed,
        "w": w,
        "recovered": digits,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bits")
    parser.add_argument("--h", type=int, default=50, help="length of the moving sum")
    parser.add_argument("--padding", type=int, default=0, help="add 0 to 71 steps")
    args = parser.parse_args()
    try:
        print(json.dumps(check(Code(args.bits, args.h, args.padding)), indent=2))
    except ValueError as exc:
        parser.error(str(exc))
