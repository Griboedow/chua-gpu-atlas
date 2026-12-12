"""Determine the signed two-strand cable from a certified parent flip."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

from flint import acb
from verify_doubled import b, certify, ctx, identity, mat, records

# isort: split

from enclose import propagate
from isotopy import edges, hull, prepare, prove, vector
from polygon import integer_diagram, projection

from validate import parts

VIEW = 3


def flights(row):
    """Recover the primitive parent and its antiperiodic first variation."""
    word = row["word"][: len(row["word"]) // 2]
    assert row["word"] == word * 2
    p = list(map(b, row["parent"]))
    H = list(map(b, row["variation"]))
    assert len(H) == len(p) - 1 == 6 * len(word) and H[-1].contains(1)
    arcs = []
    for i in range(len(H) // 3):
        A, c, U, t = parts(p, word, i)
        arcs.append((word[i // 2] if i % 2 == 0 else 0, A, c, U - c, t))
    return arcs, H


def cross(x, y):
    return vector(
        x[(i + 1) % 3, 0] * y[(i + 2) % 3, 0] - x[(i + 2) % 3, 0] * y[(i + 1) % 3, 0]
        for i in range(3)
    )


def coefficient(T, N):
    """Normal coordinates in the projected frame, up to positive scales."""
    return acb(N[2, 0], T[1, 0] * N[0, 0] - T[0, 0] * N[1, 0])


def twist(arcs, H, L):
    """Enclose the variation's angle change in half-turns."""
    W = L.inv().transpose()
    angle = b(0)
    count = 0
    for i, (_, A, _, X, t) in enumerate(arcs):
        T = A * X
        Y = vector([0, H[3 * i], H[3 * i + 1]])
        N = cross(T, Y)
        B = A.trace() * identity(3) - A.transpose()

        def value(r, A=A, B=B, T=T, N=N, t=t):
            return coefficient(
                L * ((A * (r * t)).exp() * T), W * ((B * (r * t)).exp() * N)
            )

        intervals = [(b(0), b(1), value(b(0)), value(b(1)), 0)]
        while intervals:
            left, right, z, w, depth = intervals.pop()
            I = left.union(right) * t
            h = coefficient(L * propagate(A, T, I), W * propagate(B, N, I))
            if h.contains(0):
                assert depth < 24
                mid = (left + right) / 2
                a = value(mid)
                intervals.extend(
                    [(left, mid, z, a, depth + 1), (mid, right, a, w, depth + 1)]
                )
            else:
                # The entire rectangle lies in an open half-plane.
                angle += (w / z).arg()
                count += 1
    omega = (angle / b.pi()).unique_fmpz()
    assert omega is not None and omega % 2 == 1
    return int(omega), count


def writhe(arcs, L, samples):
    """Carry the blackboard framing along the polygon isotopy."""
    vertices, cells = prepare(arcs, 1, samples)
    prove(cells, arcs, physical_cones=True)
    for a, c in zip(cells, edges(cells)):
        vel = hull(
            (L * vector(a.velocity)).entries(), (L * vector(c.velocity)).entries()
        )
        assert any(not x.contains(0) for x in vel[:2])
    diagram = integer_diagram(vertices, VIEW)
    return len(diagram.crossings), diagram.writhe()


def cable(record):
    row = certify(record, endpoints=True)
    ctx.dps = 75
    arcs, H = flights(row)
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    L = mat(projection(basis, VIEW)).transpose()
    assert L.det() > 0
    omega, count = twist(arcs, H, L)
    samples = 256 if row["id"].endswith("_CRLLLRLL") else 128
    crossings, W = writhe(arcs, L, samples)
    q = omega + 2 * W
    base, word = row["id"].split("_")
    assert len(word) % 4 == 0
    return {
        "parent": base + "_" + word[: len(word) // 2],
        "child": row["id"],
        "projection": VIEW,
        "samples_per_flight": samples,
        "crossings": crossings,
        "writhe": W,
        "angle_cells": count,
        "half_turns": omega,
        "q": q,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    rows = [r for r in records() if len(r["id"].split("_")[1]) % 4 == 0]
    assert len(rows) == 9
    with ProcessPoolExecutor(args.jobs) as pool:
        out = list(pool.map(cable, rows))
    print(json.dumps(out, indent=2))
