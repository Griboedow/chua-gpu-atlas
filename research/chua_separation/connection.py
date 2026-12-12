"""Compute the word shared by concatenations near the certified connection."""

import sys

from words import ROOT, b, ctx, link, rotate

sys.path.insert(0, str(ROOT / "research"))
from chua_infinite_components.verify import saddle


def outward_word(full):
    """Use the hulls for all normalized half returns, before polygon deformation."""
    hits = []
    assert all(U[0] > b("-1.5") or U[0] < b("1.5") for _, _, U in full)
    for r in (-1, 1):
        gap = [r * U[0] - b("1.5") for _, _, U in full]
        assert gap[0] < 0 and gap[-1] < 0
        i = 1
        while i < len(gap):
            if not gap[i].contains(0):
                i += 1
                continue
            j = i
            while gap[j].contains(0):
                j += 1
            # At any zero of the gap its derivative is 9*r*y.
            s = 1 if gap[i - 1] < 0 else -1
            assert s * gap[j] > 0
            assert all(s * r * full[k][2][1] > 0 for k in range(i, j))
            if s > 0:
                hits.append((i, "R" if r == 1 else "L"))
            i = j + 1
    return rotate("".join(g for _, g in sorted(hits)))


def verify_word(full, loop):
    def edges(polygon):
        for p, d, _ in polygon:
            yield tuple(p), tuple(x + y for x, y in zip(p, d)), 0

    assert all(200 * x + 143 * y + 106 * z > 0 for (x, y, z), _, _ in loop)
    word = link(list(edges(full)), list(edges(loop)))
    assert word == "LLRR" == outward_word(full)
    print(len(full), len(loop), word)


if __name__ == "__main__":
    ctx.dps = 100
    saddle(witness=verify_word)
