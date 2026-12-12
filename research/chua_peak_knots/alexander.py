"""Exact evaluations of a one-component oriented PD code's Alexander minor."""

from heapq import heappop, heappush

from flint import fmpz_mat


def crossing_sign(crossing, n):
    """PD convention: b is the outgoing overpass label precisely at a + crossing."""
    a, b, c, d = crossing
    m = 2 * n
    assert (a + 1) % m == c
    assert (b - d) % m in (1, m - 1) and n > 1
    return 1 if (d + 1) % m == b else -1


def minor(pd, t):
    """Delete the last relation and arc from the integer Alexander matrix."""
    n = len(pd)
    assert n > 1
    # Underpass exits start new arcs. Carry the arc through every overpass.
    arc = {c: i for i, (_, _, c, _) in enumerate(pd)}
    assert len(arc) == n
    current = arc[max(arc)]
    for j in range(2 * n):
        current = arc.setdefault(j, current)
    rows = []
    for crossing in pd[:-1]:
        a, b, c, d = crossing
        assert arc[b] == arc[d] and arc[a] != arc[c]
        u, v = (t, -1) if crossing_sign(crossing, n) == 1 else (1, -t)
        row = {}
        for label, coefficient in ((a, u), (c, v), (b, -u - v)):
            j = arc[label]
            if j < n - 1:
                row[j] = row.get(j, 0) + coefficient
        rows.append({j: x for j, x in row.items() if x})
    return rows


def absolute_determinant(rows):
    """Eliminate sparse unit pivots first, then take an exact dense determinant."""
    cols = [set() for _ in rows]
    queue = []
    for i, row in enumerate(rows):
        for j in row:
            cols[j].add(i)

    def offer(i):
        # The score only orders work. Every pivot is checked again on removal.
        best = min(
            ((len(cols[j]), j) for j, t in rows[i].items() if abs(t) == 1), default=None
        )
        if best:
            count, j = best
            heappush(queue, ((count - 1) * (len(rows[i]) - 1), i, j))

    for i in range(len(rows)):
        offer(i)
    while queue:
        _, i, j = heappop(queue)
        if not rows[i] or abs(rows[i].get(j, 0)) != 1:
            continue
        base = rows[i]
        rows[i] = None
        for k in base:
            cols[k].remove(i)
        unit = base.pop(j)
        # Clear column j by integer row operations. Expanding along that
        # column deletes row i and column j without changing |det|.
        for ii in cols[j]:
            dest = rows[ii]
            multiplier = dest.pop(j) * unit
            for k, x in base.items():
                dest[k] = dest.get(k, 0) - multiplier * x
                if dest[k]:
                    cols[k].add(ii)
                else:
                    del dest[k]
                    cols[k].remove(ii)
            offer(ii)
        cols[j] = None
    remaining = [j for j, col in enumerate(cols) if col is not None]
    if not remaining:
        return 1
    block = fmpz_mat([[r.get(j, 0) for j in remaining] for r in rows if r is not None])
    return abs(int(block.det()))


def evaluations(pd):
    """Return |Delta(-1)| and the odd part of |Delta(2)|, independent of units."""
    if len(pd) < 2:
        return 1, 1
    det = absolute_determinant(minor(pd, -1))
    value = absolute_determinant(minor(pd, 2))
    assert det % 2 == 1 and value > 0
    return det, value // (value & -value)
