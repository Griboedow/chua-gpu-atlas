"""Exact checks for the divisor count and the limiting quadratic map."""

import argparse
import json
from math import isqrt
from operator import index


def _integer(value, minimum):
    n = index(value)
    if n < minimum:
        raise ValueError(f"Expected an integer of at least {minimum}")
    return n


def windings(returns, threshold):
    """Eligible divisors for a supplied C, whose physical value is unknown."""
    N, C = _integer(returns, 1), _integer(threshold, 2)
    return [d for d in range(2, isqrt(N // C) + 1) if N % d == 0]


def total(crossings, threshold):
    """Sum the same count by block period instead of by return count."""
    X = _integer(crossings, 0) // 4
    C = _integer(threshold, 2)
    return sum(X // d - C * d + 1 for d in range(2, isqrt(X // C) + 1))


def _side(numerator, bits, d):
    """Sign of c² - c - h_c^(d-2)(0) at an interior dyadic c."""
    precision = bits + 8
    while True:
        scale = 1 << precision
        c = numerator << (precision - bits)
        low = high = 0
        for _ in range(d - 2):
            low = isqrt((c + low) * scale)
            high = isqrt((c + high) * scale) + 1
        left = c * (c - scale)
        if left < low * scale:
            return -1
        if left > high * scale:
            return 1
        # Equality here would make c a nonintegral rational root of the
        # monic integer polynomial f_c^d(0). Thus refinement terminates.
        precision *= 2


def bracket(period, bits):
    """Return lower and upper numerators of c with denominator 2**bits."""
    d, bits = _integer(period, 2), _integer(bits, 1)
    lo, hi = 1 << bits, 2 << bits
    if d == 2:
        return lo, lo
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _side(mid, bits, d) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--returns", type=int, help="N upward returns")
    mode.add_argument("--crossings", type=int, help="upper bound Q on outward marks")
    mode.add_argument("--period", type=int, help="period d of the quadratic model")
    parser.add_argument("--bits", type=int, default=64)
    parser.add_argument("--threshold", type=int, help="hypothetical integer C >= 2")
    args = parser.parse_args()
    try:
        if args.period is not None:
            if args.threshold is not None:
                parser.error("--period uses no threshold")
            lo, hi = bracket(args.period, args.bits)
            result = {
                "model": "x -> x^2 - c",
                "period": args.period,
                "c_numerators": [lo, hi],
                "denominator": 1 << args.bits,
            }
        else:
            if args.threshold is None:
                parser.error("Supply a hypothetical --threshold for this calculation")
            result = {
                "hypothetical_C": args.threshold,
                "scope": "arithmetic only, unknown physical threshold",
            }
            if args.returns is not None:
                ds = windings(args.returns, args.threshold)
                result.update(returns=args.returns, windings=ds, count=len(ds))
            else:
                result.update(
                    crossings=args.crossings,
                    count=total(args.crossings, args.threshold),
                )
        print(json.dumps(result, indent=2))
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
