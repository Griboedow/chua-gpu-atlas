"""Compute the first two nonconstant Jones coefficients at t = exp(h)."""

import argparse
import json
from bisect import bisect_left
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import regina

ROOT = Path(__file__).resolve().parents[2]


def chords(knot):
    """List (first visit, second visit, first is under, crossing sign)."""
    assert knot.countComponents() == 1 and knot.isClassical()
    ends = [[] for _ in range(knot.size())]
    for i, x in enumerate(knot.gaussData()):
        assert 1 <= abs(x) <= len(ends)
        ends[abs(x) - 1].append((i, x < 0))
    result = []
    for i, ((a, under), (b, other)) in enumerate(ends):
        assert a < b and under != other
        result.append((a, b, under, knot.crossing(i).sign()))
    return sorted(result)


def jones_coefficients(knot):
    """Use crossing changes to a descending diagram. Bit sets index chords."""
    rows = chords(knot)
    n = len(rows)
    bits = [1 << i for i in range(n)]
    all_bits = (1 << n) - 1
    under = sum(bits[i] for i, r in enumerate(rows) if r[2])
    positive = sum(bits[i] for i, r in enumerate(rows) if r[3] > 0)
    # Which crossings will be positive once every first visit is over?
    final_positive = positive ^ under

    # Active chords immediately before each endpoint. Each pair of visits
    # toggles one bit twice. The XOR excludes all non-interleaving chords
    # except the current one, whose bit must also be removed.
    starts = [r[0] for r in rows]
    active = [0] * (2 * n)
    for i, (a, b, _, _) in enumerate(rows):
        active[a] = active[b] = bits[i]
    current = 0
    for j, mask in enumerate(active):
        active[j] = current
        current ^= mask
    assert current == 0
    adjacent = [active[a] ^ active[b] ^ bits[i] for i, (a, b, _, _) in enumerate(rows)]

    def second(mask):
        """Quadratic coefficient of this oriented subdiagram before the flip."""
        # Among the under-first chords, pair contributions cancel. For
        # over-first chords the current sign already equals the final sign.
        over = mask & ~under
        todo = mask & under
        plus = over & final_positive
        minus = over & ~plus
        total = 0
        while todo:
            i = todo.bit_length() - 1
            todo ^= bits[i]
            total += rows[i][3] * (
                (adjacent[i] & plus).bit_count() - (adjacent[i] & minus).bit_count()
            )
        assert total % 2 == 0
        return -3 * (total // 2)

    initial = quadratic = second(all_bits)
    cubic = 0
    for i, (_, b, change, sign) in enumerate(rows):
        if not change:
            continue
        # Smoothing gives two components. Exactly the interleaving chords
        # connect those components. The remaining chords belong to one or
        # the other according to the position of their first endpoint.
        between = adjacent[i]
        twice_link = 2 * (between & positive).bit_count() - between.bit_count()
        assert twice_link % 2 == 0
        link = twice_link // 2
        stop = bisect_left(starts, b)
        inside = ((1 << stop) - (1 << (i + 1))) & ~between
        outside = all_bits ^ (inside | between | bits[i])
        parts = second(inside) + second(outside)
        after = quadratic + 3 * link * sign
        cubic += sign * (quadratic + after - 2 * parts - 3 * link * link)
        quadratic = after
        under ^= bits[i]
        positive ^= bits[i]
    assert quadratic == 0 and under == 0 and positive == final_positive
    return initial, cubic


def calculate(item):
    key, entry = item
    knot = regina.Link.fromSig(entry["signature"])
    assert knot.sig(False, False, False) == entry["signature"]
    second, third = jones_coefficients(knot)
    return key, {"jones_2": second, "jones_3": third}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    archive = ROOT / "results/chua-peak-knots/diagrams.json"
    records = json.loads(archive.read_text())
    with ProcessPoolExecutor(args.jobs) as pool:
        print(json.dumps(dict(pool.map(calculate, records.items())), indent=2))
