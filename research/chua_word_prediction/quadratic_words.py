"""Generate critical-orbit words for x**2+c with no parameter scan.

The Chua code uses C at zero, L for x>0 and R for x<0. Equivalently,
u = -x has unimodal maximum at zero with its ordinary L, C, R names.
The test is on the orbit of the critical value, so move C to the END
before comparing with shifts. Only words with a single initial C are
generated. Exact critical period includes period-doubled windows.

Run "python quadratic_words.py 25" for the model candidates for K=25
and "python quadratic_words.py --period 5" for critical period 5.
The period cap is a workload bound. Unexamined periods are returned
explicitly. This model does not assert existence or uniqueness in Chua.
"""

import argparse
import json


def compare(a, b):
    """Sign of a-b in parity-lexicographic order, zero on a shared prefix."""
    direction = 1
    for x, y in zip(a, b):
        if x != y:
            return direction * (1 if "LCR".index(x) > "LCR".index(y) else -1)
        if x == "R":
            direction = -direction
    return 0


def admissible(word):
    """Require the critical value itinerary to strictly dominate all shifts."""
    if not word.startswith("C") or set(word[1:]) - {"L", "R"}:
        return False
    value = word[1:] + "C"
    return all(compare(value, value[i:]) > 0 for i in range(1, len(value)))


def words(n):
    """Yield the period-n critical words, including C for n=1.

    A prefix already strictly smaller than any of its suffixes cannot
    extend to an admissible sequence, since the first mismatch persists.
    """
    if n < 1:
        raise ValueError("period must be positive")

    def extend(prefix):
        if len(prefix) == n - 1:
            w = "C" + prefix
            if admissible(w):
                yield w
            return
        for symbol in "LR":
            s = prefix + symbol
            if all(compare(s, s[i:]) >= 0 for i in range(1, len(s))):
                yield from extend(s)

    yield from extend("")


BASES = {"S08": 5, "S11": 5, "E05": 7}


def periods_for_peaks(k, p):
    """Invert K = n*p for odd n, K = n*p/2 for even n."""
    if k <= 0 or p <= 0 or not p % 2:
        raise ValueError("positive peak count and positive odd chart order required")
    m, rem = divmod(k, p)
    if rem:
        return ()
    return (m, 2 * m) if m % 2 else (2 * m,)


def by_peaks(k, cap=12, bases=None):
    """List conditional candidates and the exact list of skipped periods.

    A chart's p counts x' zeros on one signed step, not x maxima on it.
    The input p must remain valid along the lifted orbit. Recheck all
    actual critical counts on the affine flights after solving.
    """
    if cap < 1:
        raise ValueError("period cap must be positive")
    bases = BASES if bases is None else bases
    candidates, skipped = [], []
    for chart, p in bases.items():
        for n in periods_for_peaks(k, p):
            if n > cap:
                skipped.append((chart, n))
                continue
            candidates.extend((chart, w) for w in words(n))
    return {"K": k, "candidates": candidates, "skipped": skipped}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("K", type=int, nargs="?")
    parser.add_argument("--period", type=int)
    parser.add_argument("--cap", type=int, default=12)
    args = parser.parse_args()
    if (args.period is None) == (args.K is None):
        parser.error("Supply either K or --period n")
    if args.period is not None:
        if not 1 <= args.period <= args.cap:
            parser.error("requested period lies outside 1..cap")
        output = list(words(args.period))
    else:
        output = by_peaks(args.K, args.cap)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
