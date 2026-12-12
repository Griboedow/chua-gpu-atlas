"""Interval certificate of an ambient isotopy to a specified integer polygon.

Supply periodic multiple-shooting records on the classical Chua section.
Pass the integer vertices to polygon.integer_diagram for a knot diagram.
No assertions may be disabled. Failure to certify leaves the case unresolved.
"""

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from typing import NamedTuple

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
import enclose as iv

SCALE = 10**26
U = b(0.5, 0.5)


class Cell(NamedTuple):
    r: int
    h: b
    start: tuple
    end: tuple
    box: tuple
    velocity: tuple
    base_velocity: tuple


def vector(u):
    return mat(3, 1, list(u))


def hull(a, c):
    return tuple(x.union(y) for x, y in zip(a, c))


def delta(a, c):
    return tuple(x - y for x, y in zip(a, c))


def edges(xyz):
    return xyz[1:] + xyz[:1]


def refinements(row, field_fn=None):
    """Reuse the fixed-beta Krawczyk check and its enclosed section boxes."""
    inv = row["inv"]
    code = row["regions"][::2]
    assert inv in (-1, 1) and row["regions"][1::2] == [0] * len(code)
    entry = {"code": code, "symmetric": inv == -1}
    root = {
        "beta": str(row["beta"]),
        "starts_yz": [v[1:] for v in row["states"]],
        "times": row["t"],
    }
    witness = []
    if field_fn is None and "offsets" in row:
        from validate import shifted

        field_fn = shifted(row["offsets"])
    if field_fn is None and "params" in row:
        raise ValueError(
            "specify exact offsets from the rational base or an explicit field_fn"
        )
    proof = iv.certify(
        entry, root, qr="1e-62", br="1e-85", field_fn=field_fn, witness=witness
    )
    assert proof["status"] == "passed" and len(witness) == len(row["regions"])
    return {
        "beta": proof["beta"],
        "beta_radius": proof["beta_radius"],
        "peaks": proof["full_period_x_maxima"],
    }, witness


def unpack_witness(row, witness):
    """Assume a validated orbit. Check the region sequence and seam convention."""
    code = row["regions"][::2]
    assert row["inv"] in (-1, 1)
    assert len(witness) == len(row["regions"]) > 0 and len(witness) % 2 == 0
    data = []
    for i, (A, c, q, s, e, t, r, flip) in enumerate(witness):
        seam = row["inv"] if i + 1 == len(witness) else 1
        start = code[i // 2]
        stop = code[((i + 1) // 2) % len(code)] * seam
        assert t > 0 and abs(start) == 1 and (s, e, flip) == (start, stop, seam)
        assert r == row["regions"][i] == (start if i % 2 == 0 else 0)
        data.append((r, A, c, vector([s, *q]) - c, t))
    return data


def prepare(data, inv, samples):
    """Enclose all exact endpoints and physical velocities on a uniform mesh."""
    vertices = []
    spans = []
    for r, A, c, v, t in data:
        h = t / samples
        E = (A * h).exp()
        # The same enclosing exponential applies to every partial step.
        V = A * iv.propagate(A, iv.identity(3), h * U)
        for _ in range(samples):
            x = (v + c).entries()
            vertices.append(
                tuple(int((a * SCALE).mid().floor().unique_fmpz()) for a in x)
            )
            spans.append((r, h, tuple(x), (V * v).entries()))
            v = E * v
    if inv == -1:
        vertices += [tuple(-a for a in x) for x in vertices]
        spans += [
            (-r, h, tuple(-a for a in x), tuple(-a for a in v)) for r, h, x, v in spans
        ]
    starts = [
        hull(x, tuple(b(a) / SCALE for a in p))
        for (_, _, x, _), p in zip(spans, vertices)
    ]
    cells = []
    for (r, h, _, v), p, q, x, y in zip(
        spans, vertices, edges(vertices), starts, edges(starts)
    ):
        velocity = hull([a * h for a in v], [b(j - i) / SCALE for i, j in zip(p, q)])
        # Mean value bounds on the straight-line homotopy, from both ends.
        box = tuple(
            (a + U * d).intersection(c - U * d) for a, c, d in zip(x, y, velocity)
        )
        cells.append(Cell(r, h, x, y, box, velocity, tuple(v)))
    return vertices, cells


def excludes(D, V, scalar):
    """Certify D != s*V for any scalar s in the given interval."""
    for x, v in zip(D, V):
        if not v.contains(0):
            new = x / v
            if not scalar.overlaps(new):
                return True
            scalar = scalar.intersection(new)
    return any(not x.overlaps(scalar * v) for x, v in zip(D, V))


def synchronous(a, c, A, hull_exp):
    """Bound gamma_a(t) - gamma_c(t) at a COMMON relative time.

    Both arcs must lie on the same affine piece. Their difference satisfies
    D' = h_a A D + (h_a-h_c) F_c.  Variation of constants bounds D(t)
    using a single interval matrix for all t. Polygon endpoint differences
    also lie in this enclosure after union with the terminal enclosure.
    """
    M = hull_exp
    d0 = delta(a.start, c.start)
    d1 = delta(a.end, c.end)
    velocity = vector(c.base_velocity)
    rough = M * vector(d0) + (M * velocity) * ((a.h - c.h) * U)
    curvature = (A * (A * rough)) * (a.h * a.h) + (A * velocity) * (
        (a.h - c.h) * (a.h + c.h)
    )
    D = [x + b(0, m.abs_upper() / 8) for x, m in zip(hull(d0, d1), curvature.entries())]
    return excludes(D, c.velocity, b(0, 1)) or excludes(D, a.velocity, b(0, 1))


def prove(cells, data, *, physical_cones=False):
    mats = {r: A for r, A, _, _, _ in data}
    for r, A, _, _, _ in data:
        mats.setdefault(-r, A)
    cache = {}
    n = len(cells)
    counts = Counter()
    for i, (a, c) in enumerate(zip(cells, edges(cells))):
        if all(x.contains(0) for x in hull(a.velocity, c.velocity)):
            raise ValueError(f"unresolved adjacent pair at {i} on {n} cells")
    # Exact integer broad phase, rounded outwards.
    boxes = []
    for i, a in enumerate(cells):
        span = [
            (
                int((x * SCALE).lower().floor().unique_fmpz()),
                int((x * SCALE).upper().ceil().unique_fmpz()),
            )
            for x in a.box
        ]
        boxes.append((*span[0], *span[1], *span[2], i))
    active = []
    for lo, hi, b0, b1, c0, c1, i in sorted(boxes):
        active = [s for s in active if s[0] >= lo]
        a = cells[i]
        for _, B0, B1, C0, C1, j in active:
            if b1 < B0 or B1 < b0 or c1 < C0 or C1 < c0 or abs(i - j) in (1, n - 1):
                continue
            c = cells[j]
            vel = hull(a.velocity, c.velocity)
            if excludes(delta(a.end, c.start), vel, b(1, 1)) or excludes(
                delta(c.end, a.start), vel, b(1, 1)
            ):
                counts["end_cone"] += 1
                continue
            if physical_cones:
                # The two subarcs may have very different physical durations.
                # Divide velocities by h before taking the convex hull. Every
                # positive sum of two displacements then lies in this hull
                # scaled by a time in [0, h_a+h_c]. See FOX75.md.
                assert a.h > 0 and c.h > 0
                vp = hull(
                    tuple(x / a.h for x in a.velocity),
                    tuple(x / c.h for x in c.velocity),
                )
                scalar = (a.h + c.h) * U
                if excludes(delta(a.end, c.start), vp, scalar) or excludes(
                    delta(c.end, a.start), vp, scalar
                ):
                    counts["physical_end_cone"] += 1
                    continue
            if a.r == c.r:
                key = id(a.h)
                A = mats[a.r]
                if key not in cache:
                    cache[key] = iv.propagate(A, iv.identity(3), U * a.h)
                if synchronous(a, c, A, cache[key]):
                    counts["synchronous"] += 1
                    continue
            raise ValueError(f"unresolved pair {i}/{j} on {n} cells")
        active.append((hi, b0, b1, c0, c1, i))
    counts["adjacent"] = n
    counts["disjoint_boxes"] = n * (n - 1) // 2 - sum(counts.values())
    return dict(counts)


def certify_polygon(
    row, samples=None, *, field_fn=None, witness=None, physical_cones=False
):
    """Return exact integer vertices and summary. Raise if unresolved.

    Inputs are multiple-shooting seeds with keys beta, inv, regions, states, t.
    Decode decimal beta as a string. Supply an explicit mesh size to override
    the default search. The field must have a fixed affine law per region,
    and must be odd under inversion when inv == -1.
    Optional offsets are relative to (9,-8/7,-5/7).
    Set physical_cones to compare directions after dividing by cell durations.
    A supplied witness
    MUST be the validated flight list from a successful call to
    validate.normalized, validate.patch, or enclose.certify. That caller
    then supplies the entire existence and parameter certificate.
    """
    attempts = (64, 128, 256, 512) if samples is None else (samples,)
    with ctx.workdps(125):
        if witness is None:
            proof, witness = refinements(row, field_fn)
        else:
            if field_fn is not None:
                raise ValueError("a validated witness already specifies its field")
            proof = {"source": "validated_witness"}
        data = unpack_witness(row, witness)
        for n in attempts:
            if type(n) is not int or n < 4:
                raise ValueError("use at least four subdivisions per flight")
            vertices, cells = prepare(data, row["inv"], n)
            try:
                counts = prove(cells, data, physical_cones=physical_cones)
                break
            except ValueError:
                if n == attempts[-1]:
                    raise
        result = {
            "id": row.get("id"),
            **proof,
            "samples": n,
            "vertices": len(cells),
            "pairs": counts,
            "scale": SCALE,
            "sha256": hashlib.sha256(
                json.dumps(vertices, separators=(",", ":")).encode()
            ).hexdigest(),
            "status": "certified",
        }
        return vertices, result
