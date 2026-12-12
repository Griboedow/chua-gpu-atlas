"""Reconstruct the table without chart constants and certify the short codes.

The counterexample at the end verifies two distinct exact +1/2 signed
return markers, with the same discrete code and central extremum counts.
"""

import csv
import json
from itertools import combinations
from unittest.mock import patch

from flint import arb, arb_mat

from seeds import HERE, itinerary, reconstruct, signed
from validate import certify_path, normalized


def verified_code(row):
    """Canonical cyclic address, with central extremum counts as extra data."""
    flights = []
    summary = normalized(row, witness=flights)
    turns = []
    for A, c, yz, entry, end, t, r, _ in flights:
        U = arb_mat([[entry], [yz[0]], [yz[1]]])
        turns.append(certify_path(A, c, U - c, t, r, entry, end)[1])
    assert all(k % 2 == 1 for k in turns[::2])
    sides = [a[3] for a in flights[::2]]
    y = [a[3] * a[2][0] for a in flights[::2]]
    assert all(not u.overlaps(v) for u, v in combinations(y, 2))
    ranks = [1 + sum(v < u for v in y) for u in y]
    sw = [s * t for s, t in zip(sides, sides[1:] + [row["inv"] * sides[0]])]
    return canonical(
        sw, [(k + 1) // 2 for k in turns[::2]], ranks, turns[1::2]
    ), summary


def canonical(sw, peaks, ranks, middle):
    """Rotate all columns together. Fix the phase by the lowest signed y."""
    i = list(ranks).index(1)
    return tuple(
        tuple(int(v) for v in list(xs)[i:] + list(xs)[:i])
        for xs in (sw, peaks, ranks, middle)
    )


def check():
    import lift

    with (HERE / "addresses.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    with patch.dict(lift.SEEDS, clear=True):
        lift.center.cache_clear()
        roots = {r["id"]: r for r in reconstruct(rows)}
    count = 0
    for row in rows:
        if row["chart"]:
            continue
        root = roots[row["id"]]
        inv, sw, peaks, ranks = itinerary(row)
        address, _ = verified_code(root)
        assert root["inv"] == inv
        assert address[:3] == canonical(sw, peaks, ranks, [])[:3]
        count += 1
    assert len(roots) == 38 and count == 15

    seen = {}
    for root in signed([3, 1, -1, -1], True):
        address, cert = verified_code(root)
        if address in seen:
            first = seen[address]
            assert arb(first["beta"]) < arb(cert["beta"])
            assert not arb(first["period"]).overlaps(arb(cert["period"]))
            return {
                "reconstructed_without_chart_constants": len(roots),
                "certified_short_addresses": count,
                "same_switches_peaks_ranks_and_central_extrema": address,
                "distinct_orbits": [
                    {k: item[k] for k in ("beta", "period", "peaks", "multipliers")}
                    for item in (first, cert)
                ],
            }
        seen[address] = cert
    raise ArithmeticError("counterexample unresolved")


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
