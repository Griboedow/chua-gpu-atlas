"""Invert the single-excursion theorem by peak count, including two possible symmetries."""

import argparse
from operator import index

from flint import arb, ctx
from predict import LAMBDA, MIN_PERIOD, WIDTH, enclosures


def periods(peaks):
    n, extra = divmod(index(peaks), 5)
    if extra or 2 * n < MIN_PERIOD:
        return []
    return ([n] if n % 2 and n >= MIN_PERIOD else []) + [2 * n]


def tail(first):
    """Enclose the sum of widths, counting each beta interval once."""
    if index(first) < MIN_PERIOD:
        raise ValueError(f"Requires a signed period p >= {MIN_PERIOD}")
    with ctx.workdps(145):
        factor = arb(LAMBDA, "1e-99") ** -2
        return enclosures(first)[2] / (1 - factor)


def ratio(p, q):
    """Bound W_p/W_q using a single power of the common multiplier."""
    if min(index(p), index(q)) < MIN_PERIOD:
        raise ValueError(f"Both periods must be >= {MIN_PERIOD}")
    if p == q:
        return arb(1)
    with ctx.workdps(145):
        c = arb(WIDTH[0]) / arb(WIDTH[1])
        return c.union(1 / c) * arb(LAMBDA, "1e-99") ** (2 * (q - p))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("peaks", type=int)
    parser.add_argument(
        "--interior",
        action="store_true",
        help="also try to certify strict settings by interval shooting",
    )
    args = parser.parse_args()
    ps = periods(args.peaks)
    if not ps:
        print("No prediction from this family. Other settings or families may exist.")
        return
    n = args.peaks // 5
    print(f"Upward returns = {n}, J = {4 * n}, cyclic word = (LLRR)^{n}")
    for p in ps:
        delta, _, width = enclosures(p)
        print(f"Signed period {p} ·", "symmetric" if p % 2 else "inversion pair")
        print("beta - beta_*", delta.str(10, more=True))
        print("width", width.str(10, more=True))
        if args.interior:
            from interior import certify

            c, r = certify(p)
            print(f"strict attraction on [{c} +/- {r}]")
    if len(ps) == 2:
        print("symmetric / asymmetric width", ratio(*ps).str(10, more=True))


if __name__ == "__main__":
    main()
