"""A cyclic voltage rank word determines a knot diagram in simple strips.

No trajectory, circuit parameters, knot database or numerical dependencies
are used in predict_pd.  See VOLTAGE.md for hypotheses and the proof.
"""

import itertools


def predict_pd(word):
    """Return a zero-based, oriented planar diagram. [] is a single circle."""
    ranks = word["extrema"]
    n = len(ranks)
    if (
        n < 2
        or n % 2
        or any(type(i) is not int for i in ranks)
        or sorted(ranks) != list(range(n))
    ):
        raise ValueError("expected an even, nonempty permutation of extremum ranks")
    direction = [1 if ranks[i] < ranks[(i + 1) % n] else -1 for i in range(n)]
    if any(direction[i] == direction[i - 1] for i in range(n)):
        raise ValueError("maxima and minima must alternate")
    active = {1: [], -1: []}
    events = [[] for _ in ranks]
    crossings = []

    def pull(sign, arc, target):
        order = active[sign]
        j = order.index(arc)
        while j > target:
            above = order[j - 1]
            order[j - 1], order[j] = arc, above
            events[arc].append(len(crossings))
            events[above].append(len(crossings))
            crossings.append((arc, above, sign < 0))
            j -= 1

    permutation = sorted(range(n), key=ranks.__getitem__)
    p = 0
    for left, pos, neg in [*word["cuts"], (n, [], [])]:
        if type(left) is not int or not p <= left <= n:
            raise ValueError("cuts out of order")
        for i in permutation[p:left]:
            before = (i - 1) % n
            if direction[i] > 0:  # local minimum
                active[1].insert(0, i)
                active[-1].insert(0, before)
            else:  # local maximum
                for sign, arc in ((1, before), (-1, i)):
                    pull(sign, arc, 0)
                    active[sign].pop(0)
        p = left
        for sign, target in ((1, pos), (-1, neg)):
            if any(type(i) is not int for i in target) or sorted(
                active[sign]
            ) != sorted(target):
                raise ValueError(
                    "cut must list every active arc of this direction once"
                )
            for j, arc in enumerate(target):
                pull(sign, arc, j)

    # Traverse in time, not sweep order, to number the outgoing edges.
    labels = {}
    for i, sequence in enumerate(events):
        if direction[i] < 0:
            sequence.reverse()
        for event in sequence:
            labels[event, i] = len(labels)
    m = len(labels)
    pd = []
    for i, (under, over, negative) in enumerate(crossings):
        a, b = labels[i, under], labels[i, over]
        pd.append(((a - 1) % m, (b - 1 + negative) % m, a, (b - negative) % m))
    return pd


def _strict_order(items):
    order = sorted(range(len(items)), key=items.__getitem__)
    if any(not items[i] < items[j] for i, j in itertools.pairwise(order)):
        raise ValueError("unresolved rank")
    return order


def encode(extrema, sections):
    """Convert observations to a finite rank word.

    extrema is in cyclic time order. sections maps each cut voltage to
    (arc number, absolute voltage speed) pairs. The outgoing arc at
    extremum i has number i. Scalars may also be Arb balls.
    """
    n = len(extrema)
    ranks = [None] * n
    for rank, i in enumerate(_strict_order(extrema)):
        ranks[i] = rank
    cuts = []
    for level, samples in sorted(sections.items()):
        if any(not (x < level or x > level) for x in extrema):
            raise ValueError("section touches extremum")
        by_sign = [[], []]
        for i, speed in samples:
            if not (0 <= i < n and speed > 0):
                raise ValueError("invalid arc or speed")
            by_sign[int(extrema[i] > level)].append((i, speed))
        orders = []
        for group in by_sign:
            order = _strict_order([v for _, v in group])
            orders.append([group[j][0] for j in order])
        cuts.append([sum(x < level for x in extrema), *orders])
    word = {"extrema": ranks, "cuts": cuts}
    predict_pd(word)
    return word
