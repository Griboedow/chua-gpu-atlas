"""Predict a closed braid and card properties from a symbolic word alone.

This file and quadratic_words.py use no trajectory, parameter estimate, or
knot database. Run python model.py CRLRRRLRLR or python model.py --batch.
"""

import argparse
import json
from functools import cmp_to_key

from quadratic_words import BASES, admissible, compare, words


def order(word):
    # x^2+c, in increasing x order. compare() orders u=-x.
    cuts = [word[i:] + word[:i] for i in range(len(word))]
    return sorted(
        range(len(word)), key=cmp_to_key(lambda i, j: -compare(cuts[i], cuts[j]))
    )


def transfer(top, bottom, sign):
    current = list(top)
    braid = []
    for i, label in enumerate(bottom):
        j = current.index(label)
        while j > i:
            current[j - 1], current[j] = current[j], current[j - 1]
            braid.append(j * sign)
            j -= 1
    if current != bottom:
        raise ValueError("transfer must be a permutation")
    return braid


def blocks(word):
    idx = order(word)
    n = len(word)
    sides = [idx, idx] if n % 2 else [[i for i in idx if i % 2 == r] for r in (0, 1)]
    return [
        transfer(sides[r], [(i - 1) % n for i in sides[1 - r]], (-1) ** r)
        for r in (0, 1)
    ]


def name(word):
    """Closed forms in two subseries. Otherwise the braid specifies the knot."""
    n = len(word)
    if n < 3 or word == "CRL" + "R" * (n - 3):
        return "unknot"
    if n % 2 == 0 and n >= 6 and word == "CRLRRR" + "LR" * ((n - 6) // 2):
        m = n // 2
        k = m // 2
        return f"T({k},-{2 * k + (1 if m % 2 else -1)})" if k > 1 else "unknot"
    return None


def forecast(word, chart="S08"):
    if not admissible(word) or chart not in BASES:
        raise ValueError("invalid critical word or chart")
    n = len(word)
    q = n if n % 2 else n // 2
    right, left = blocks(word)
    return {
        "chart": chart,
        "word": word,
        "peaks": BASES[chart] * q,
        "upward_returns": q,
        "symmetric": bool(n % 2),
        "lobes": 2,
        "outer_visits": 4 * q,
        "radius": 0.25 if n % 2 else 0.5,
        "strands": q,
        "braid": right + left,
        "knot": name(word),
    }


def cases():
    for n in range(3, 11):
        yield from words(n)
    for n in range(11, 20):
        yield "CRL" + "R" * (n - 3)
    for i in range(3, 8):
        yield "CRLRRR" + "LR" * i


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("word", nargs="?")
    p.add_argument("--chart", choices=BASES, default="S08")
    p.add_argument("--batch", action="store_true")
    a = p.parse_args()
    if a.batch:
        for w in cases():
            for chart in BASES:
                print(json.dumps(forecast(w, chart), separators=(",", ":")))
    elif a.word:
        print(json.dumps(forecast(a.word, a.chart), indent=2))
    else:
        p.error("supply a word or --batch")
