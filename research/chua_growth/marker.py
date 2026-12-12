"""Read variable-length RL/RLL tiles by aligning them with a single LL marker."""

import argparse
import json
from operator import index

from codes import reversals

PREFIX = "RL" + "RL" + "RLL" + "RL"
TRAILER = "RL"
TILES = ("RL", "RLL")
REFERENCES = (2, 7)  # Starts of RL in PREFIX, one of each parity.


def composition_count(n):
    """Number of ordered sums of twos and threes of total length n."""
    a, b, c = 1, 0, 1
    if index(n) < 0:
        raise ValueError("A length cannot be negative")
    for _ in range(n):
        a, b, c = b, c, a + b
    return a


def start(G, H):
    if index(G) < 300 or index(H) < 100:
        raise ValueError("Use G >= 300 and H >= 100")
    return 2 + G + H


def encode(bits, padding=0, G=300, H=100):
    """Construct the scalar block code. The empty composition has length zero."""
    start(G, H)
    if not 0 <= index(padding) <= 3:
        raise ValueError("Use padding between 0 and 3")
    if set(bits) - {"0", "1"}:
        raise ValueError("Use binary digits")
    data = "".join(TILES[int(e)] for e in bits)
    W = PREFIX + data + TRAILER
    P = "CR" + "L" * G + "R" * H + W
    S = len(P) + 1
    u = len(P) + S
    T = u + 1 + padding
    return P + "R" * S + "LL" + "R" * T


def decode(d, linking, G=300, H=100):
    """Recover a composition from d and a function v(k), with no tile count."""
    p = (index(d) - 5) // 4
    u = 2 * p + 1
    a = start(G, H)
    end = p - a - len(TRAILER)
    if end < len(PREFIX):
        raise ValueError("Word too short for the marker construction")

    def read(offset):
        return index(linking(u - a - offset))

    reference = tuple(map(read, REFERENCES))
    offset = len(PREFIX)
    bits = []
    while offset < end:
        bit = abs(read(offset) - reference[offset % 2])
        if bit not in (0, 1):
            raise ValueError("Inconsistent linking differences")
        bits.append(str(bit))
        offset += 2 + bit
    if offset != end:
        raise ValueError("Recovered tiles overrun the data length")
    return "".join(bits)


def check(bits, padding=0, G=300, H=100):
    """Compute D by comparing cyclic shifts and check the signed differences."""
    word = encode(bits, padding, G, H)
    d = len(word)
    p = (d - 5) // 4
    a = start(G, H)
    u = p + p + 1
    data_end = p - len(TRAILER)
    offsets = list(REFERENCES) + [
        i - a for i in range(a + len(PREFIX), data_end) if word[i] == "R"
    ]
    lags = [u - a - y for y in offsets]
    D = [reversals(word, k) for k in lags]
    if any(n % 2 for n in D):
        raise ArithmeticError("Odd reversal count")
    for y, count, bit in zip(offsets[2:], D[2:], bits, strict=True):
        if count - D[y % 2] != 2 * int(bit):
            raise ArithmeticError("Same-parity calibration failed")
    w = [n // 2 for n in D]
    by_lag = dict(zip(lags, w, strict=True))
    recovered = decode(d, by_lag.__getitem__, G, H)
    if recovered != bits:
        raise ArithmeticError("Wrong recovered composition")
    n = data_end - a - len(PREFIX)
    return {
        "input": bits,
        "G": G, "H": H, "p": p, "S": p + 1, "u": u,
        "T": d - u - 2, "d": d,
        "data_length": n, "compositions": composition_count(n),
        "offsets": offsets, "lags": lags, "reversals": D, "w": w,
        "recovered": recovered,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bits")
    parser.add_argument("--padding", type=int, default=0)
    parser.add_argument("--G", type=int, default=300)
    parser.add_argument("--H", type=int, default=100)
    print(json.dumps(check(**vars(parser.parse_args())), indent=2))
