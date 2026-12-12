"""Finite exact check for all critical words through period 12.

Pass --long path/to/return_map.py for a separate floating-point comparison.
The proof of realization uses integer interval arithmetic only, and
does not depend on either that solver or on monotonicity of kneading.
"""

import argparse
import importlib.util
import itertools
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
from quadratic_words import admissible, compare, words

if not __debug__:
    raise RuntimeError("Enable assertions, do not use -O")

BITS = 160
D = 1 << BITS
COUNTS = [1, 1, 1, 2, 3, 5, 9, 16, 28, 51, 93, 170]


def step(x, c):
    """Outward enclosure for x*x+c in units 1/D, with integer bounds."""
    a, b = x
    lo = 0 if a <= 0 <= b else min(a * a, b * b)
    hi = max(a * a, b * b)
    return lo // D + c[0], (hi + D - 1) // D + c[1]


def letter(x):
    lo, hi = x
    if hi < 0:
        return "R"
    if lo > 0:
        return "L"
    if lo == hi == 0:
        return "C"
    raise ArithmeticError("unknown sign, increase precision")


def witness(word):
    """Verify an interval with the right signs and a zero by continuity.

    Bisection only proposes a bracket. Even a poor bisection cannot
    certify a wrong code, since the final bracket test is independent.
    """
    target = word[1:] + "C"
    lo, hi = -2 * D, 0
    for _ in range(72):
        mid = (lo + hi) // 2
        x = (0, 0)
        prefix = ""
        for wanted in target:
            x = step(x, (mid, mid))
            got = letter(x)
            prefix += got
            if got != wanted:
                if compare(prefix, target) > 0:
                    lo = mid
                else:
                    hi = mid
                break
        else:
            lo = hi = mid
            break
    x = (0, 0)
    for wanted in target[:-1]:
        x = step(x, (lo, hi))
        assert letter(x) == wanted, (word, lo, hi)

    def endpoint(c):
        x = (0, 0)
        for _ in target:
            x = step(x, (c, c))
        return letter(x)

    a, b = endpoint(lo), endpoint(hi)
    assert a == "C" or b == "C" or a != b, (word, lo, hi)
    return [lo, hi]


def load_long(path):
    spec = importlib.util.spec_from_file_location("chua_reference_long", path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def audit(cap, reference=None):
    assert 1 <= cap <= len(COUNTS)
    rows, false_positives = [], []
    total, valid = 0, 0
    for n in range(1, cap + 1):
        cases = ["C" + "".join(w) for w in itertools.product("LR", repeat=n - 1)]
        accepted = [w for w in cases if admissible(w)]
        assert list(words(n)) == accepted
        assert len(accepted) == COUNTS[n - 1]
        intervals = {w: witness(w) for w in accepted}
        total += len(cases)
        valid += len(accepted)
        if reference is not None and n >= 2:
            for w in cases:
                try:
                    c, xs = reference.quad(w)
                except ValueError:
                    assert w not in intervals, ("false negative", w)
                    continue
                gap = min(map(abs, xs[1:]))
                assert (gap >= 1e-9) == (w in intervals), ("filter disagreement", w)
                if w not in intervals:
                    false_positives.append([w, c, float(gap)])
                else:
                    a, b = intervals[w]
                    assert abs(c - (a + b) / (2 * D)) < 1e-12
        rows.append(
            {
                "period": n,
                "raw": len(cases),
                "valid": len(accepted),
                "witnesses": intervals,
            }
        )
    out = {"total": total, "valid": valid, "denominator": D, "results": rows}
    if reference is not None:
        out["long_quad_extra_before_census_filter"] = false_positives
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cap", type=int, default=12)
    parser.add_argument("--long", type=Path)
    args = parser.parse_args()
    ref = load_long(args.long) if args.long else None
    print(json.dumps(audit(args.cap, ref), indent=2))
