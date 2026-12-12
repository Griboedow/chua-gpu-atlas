"""Cross-check selected knot names by independent, certified integer polygons."""

import argparse
import hashlib
import json
import random
from pathlib import Path

import regina
from flint import arb_mat as mat
from flint import ctx
from section_braids import action, enclosed, field, name, orbit_path, word
from spherogram import Link


def polygon(X, samples):
    from isotopy import prepare, prove

    arcs = []
    for i in range((len(X) - 1) // 3):
        side = (-1) ** (i // 4)
        region = 0 if i % 2 else side
        A, c = field(X[-1], region)
        value = mat([[side], [X[3 * i]], [X[3 * i + 1]]]) - c
        arcs.append((region, A, c, value, X[3 * i + 2]))
    points, cells = prepare(arcs, 1, samples)
    prove(cells, arcs, physical_cones=True)
    return points


def signature(knot):
    assert knot.isClassical() and knot.countComponents() == 1
    return knot.sig(False, False)


def power_check(braid, p, q):
    """Use uniqueness of braid roots up to conjugacy."""
    from knots import reference, to_regina

    standard = list(range(1 - p, 0)) * q
    assert braid and all(0 < abs(x) < p for x in braid)
    assert signature(to_regina(Link(braid_closure=standard))) == signature(
        reference(p, -q)
    )
    assert action(braid * p, p) == action(standard * p, p)


def project(row, samples, view):
    from knots import to_regina
    from polygon import integer_diagram

    with ctx.workdps(125):
        X = enclosed(row)
        N = (len(X) - 1) // 24
        p, q = N // 2, N if N % 2 else N - 1
        points = polygon(X, samples)
        digest = hashlib.sha256(
            json.dumps(points, separators=(",", ":")).encode()
        ).hexdigest()
    knot = to_regina(integer_diagram(points, view))
    raw = knot.size()
    regina.RandomEngine.reseedWithDefault()
    knot.simplify()
    reduced = Link(knot.pdData())
    for attempt in range(40):
        if len(reduced.crossings) == (p - 1) * q:
            sig = signature(to_regina(reduced))
            braid = reduced.braid_word()
            if (
                braid
                and max(map(abs, braid)) == p - 1
                and signature(to_regina(Link(braid_closure=braid))) == sig
            ):
                power_check(braid, p, q)
                return {
                    "returns": N,
                    "beta": row["beta"],
                    "knot": name(word(N)),
                    "samples": samples,
                    "vertices": len(points),
                    "sha256": digest,
                    "projection": view,
                    "crossings": raw,
                }
        random.seed(100 + attempt)
        reduced.simplify("global", type_III_limit=50)
    raise ArithmeticError("No direct torus reduction at this projection")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orbits", type=Path, required=True)
    parser.add_argument("--returns", type=int, required=True)
    parser.add_argument("--samples", type=int, default=512)
    parser.add_argument("--view", type=int, default=3)
    args = parser.parse_args()
    row = json.loads(orbit_path(args.orbits, args.returns).read_text())
    print(json.dumps(project(row, args.samples, args.view), indent=2))
