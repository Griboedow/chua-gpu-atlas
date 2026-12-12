"""Count, unrank and realize marker readings. Python 3.10+, standard library."""

import argparse
from itertools import product

# A state records the parity of the R run before this letter, this letter,
# the parity of the R run after it, and the length of the current L run.
# For cap=0 the L length is unused.
START = frozenset((0, x, q, int(x == "L")) for x in "RL" for q in range(2))


def response(r, x, y, q):
    if x == y == "R":
        return int(not r and not q)
    if x == y == "L":
        return 1 - r*q
    return 1 - (q if x == "R" else r)


def edges(state, cap):
    r, x, p, c = state
    for y, q in product("RL", range(2)):
        if p != (1-q if y == "R" else 0):
            continue
        a = (c+1 if cap else 1) if y == "L" else 0
        if cap and a > cap:
            continue
        yield response(r, x, y, q), (1-r if x == "R" else 0, y, q, a)


def terminal(state):
    return state[1:3] == ("R", 0)  # first R of the fixed RL trailer


def graph(cap=2):
    if cap < 0:
        raise ValueError("use a nonnegative run limit")
    states = [START]
    rows = []
    final = []
    for group in states:
        final.append(int(any(map(terminal, group))))
        targets = [set(), set()]
        for state in group:
            for digit, to in edges(state, cap):
                targets[digit].add(to)
        row = []
        for target in targets:
            if not target:
                row.append(-1)
                continue
            if target not in states:
                states.append(frozenset(target))
            row.append(states.index(target))
        rows.append(row)
    return rows, final


def advance(rows, v):
    return [sum(v[j] for j in row if j >= 0) for row in rows]


def counts(rows, v, length):
    yield v
    for _ in range(length):
        v = advance(rows, v)
        yield v


def unrank(length, rank, cap=2):
    """Return one output and a word producing it. Reads in lexicographic order."""
    rows, final = graph(cap)
    ways = list(counts(rows, final, length))
    if length < 0 or not 0 <= rank < ways[-1][0]:
        raise ValueError("unavailable rank or length")
    output = []
    node = 0
    witnesses = {s: "" for s in sorted(START)}
    for v in reversed(ways[:-1]):
        left, right = rows[node]
        weight = v[left] if left >= 0 else 0
        digit = int(rank >= weight)
        if digit:
            rank -= weight
        node = right if digit else left
        output.append(str(digit))
        witnesses = {
            to: word + s[1] for s, word in witnesses.items()
            for bit, to in edges(s, cap) if bit == digit
        }
    word = next(w for s, w in witnesses.items() if terminal(s))
    return "".join(output), word


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("length", type=int)
    parser.add_argument("--rank", type=int, default=0)
    parser.add_argument("--cap", type=int, default=2, help="0 for the unrestricted discrete code")
    args = parser.parse_args()
    reading, data = unrank(args.length, args.rank, args.cap)
    print("Distinct readings", list(counts(*graph(args.cap), args.length))[-1][0])
    print("Reading", reading)
    print("Data", data)
