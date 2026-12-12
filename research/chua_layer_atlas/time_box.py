"""Finite search domain for a prescribed number of voltage maxima.

Verifies the rational inequalities of the proof in docs/chua-orbit-bounds.md.
The elementary estimates pi < 22/7 and exp(3/2) > 21/5 are used.
Run python time_box.py K
"""

import argparse
from fractions import Fraction as F
from itertools import product
from math import factorial


def pair(x, y):
    return F(str(x)), F(str(y))


alpha = pair(9, 9.015)
beta = pair(14.0, 14.7)
h0, h1 = pair(-1.30, -1.27), pair(2.57, 2.58)
center, outer = pair(2.16, 2.27), pair(-4, -3.9)


def prove_bounds():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for h, interval, orient in ((h0, center, 1), (h1, outer, -1)):
        for a, b, q in product(alpha, beta, h):

            def poly(z, q=q, b=b, a=a):
                return (z + q) * (z * z + z + b) - a * z

            assert poly(interval[0]) < 0 < poly(interval[1])
            for l in interval:
                r = orient * l
                decay = (r + orient * (1 + q)) / 2
                assert 2 < r <= 4 and 0 < decay <= 1
                assert abs(q) * b / r - 1 > F(25, 4)
                if orient == -1:
                    assert decay >= F("0.16") and r >= F("3.9")
                    assert abs(q) * b / r < 10
    # Uniform infinity norm of residues of (zI-A1)^-1 e1.
    assert 16 + 4 + beta[1] < 2 * (F("3.9") ** 2 + F("2.5") ** 2)
    assert 10 + 4 + beta[1] < 2 * 5 * F("3.9")
    assert h1[1] - h0[0] < 4
    assert 4 * (2 / F("3.9") + 4 / F("0.16")) < 103
    # L = (k+2) pi/omega.  (1 + decay/r)*L < 2(k+2).
    assert F(3, 2) * F(22, 7) / F("2.5") < 2
    assert sum(F(3, 2) ** i / factorial(i) for i in range(6)) > 1 + F(8) / F("2.5")
    assert 4 + 4 * F("4.75") == 23
    for da, dm0, dm1 in [
        (0, 0, 0),
        ("0.006", "-0.00035", "0.00027"),
        ("0.01086", "0.001086", 0),
        ("0.015", "0.0015", 0),
        ("0.011", "-0.0007", "0.0004"),
    ]:
        al = 9 + F(da)
        assert alpha[0] <= al <= alpha[1]
        assert h0[0] <= al * (-F(1, 7) + F(dm0)) <= h0[1]
        assert h1[0] <= al * (F(2, 7) + F(dm1)) <= h1[1]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("K", type=int, nargs="?")
    args = p.parse_args()
    prove_bounds()
    print("All rational inequalities passed")
    if args.K is not None:
        k = args.K
        if k <= 0:
            p.error("K must be a positive integer")
        print(
            {
                "max_flights": 4 * k,
                "max_period": 23 * k,
                "max_abs_coord": 103,
                "total_extrema": 2 * k,
                "max_unknowns_with_beta": 12 * k + 1,
            }
        )
