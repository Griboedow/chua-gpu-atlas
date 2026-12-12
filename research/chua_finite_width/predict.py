"""Enclosures for the signed single-excursion family on the lossless beta line."""

import argparse
import operator

from flint import arb, ctx

BETA = "14.306359099961459815367654506161478242137549881069037065959701153195772946237591848206774035704800029371799165716042920140377359931680721058"
LAMBDA = "1.6472497633759006122185084864823394408564481264501023817123478987647100124223809212895181388493054917823140523922797398603839"
DISTANCE = ("2.21089e-8", "2.21155e-8")
WIDTH = ("2.79589e-14", "2.79754e-14")
MIN_PERIOD = 54
EXCURSION = 27


def enclosures(p):
    """Return Arb balls for the displacement, absolute location and width."""
    p = operator.index(p)
    if p < MIN_PERIOD:
        raise ValueError(f"Requires a signed period p >= {MIN_PERIOD}")
    with ctx.workdps(145):
        factor = arb(LAMBDA, "1e-99") ** (EXCURSION - p)
        offset = (
            (-1 if p % 2 else 1) * arb(DISTANCE[0]).union(arb(DISTANCE[1])) * factor
        )
        beta = arb(BETA, "4e-102") + offset
        width = arb(WIDTH[0]).union(arb(WIDTH[1])) * factor**2
        return offset, beta, width


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int, help="least signed period, at least 54")
    args = parser.parse_args()
    p = args.p
    if p < MIN_PERIOD:
        parser.error(f"Requires a signed period p >= {MIN_PERIOD}")
    n = p if p % 2 else p // 2
    displacement, location, width = enclosures(p)
    print(f"p = {p}, N = {n}, peaks = {5 * n}, linking = ({2 * n}, {2 * n})")
    print("Centrally symmetric orbit" if p % 2 else "Inversion pair")
    print("beta - beta_*", displacement.str(10, more=True))
    print("beta (outer enclosure only)", location.str(110))
    print("width", width.str(10, more=True))


if __name__ == "__main__":
    main()
