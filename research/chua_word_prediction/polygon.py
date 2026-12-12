"""Section-aligned, rounded polygons with integer crossing predicates.

The integer projection tests are exact for the stored vertex convention.
The isotopy between a polygon and the ODE curve is NOT certified.
"""

from fractions import Fraction

from enclose import field
from flint import arb, arb_mat, ctx
from spherogram import Link


def vertices(row, samples=96):
    ctx.dps = 75
    if samples < 4:
        raise ValueError("use at least four subdivisions per arc")
    xyz = []
    mats = {r: field(arb(row["beta"]), r) for r in (-1, 0, 1)}
    for j, (r, start, duration) in enumerate(
        zip(row["regions"], row["states"], row["t"])
    ):
        A, c = mats[r]
        v = arb_mat(3, 1, [arb(x) for x in start]) - c
        t = arb(duration)
        end = row["states"][(j + 1) % len(row["t"])]
        sign = row["inv"] if j + 1 == len(row["t"]) else 1
        final = sign * arb_mat(3, 1, [arb(x) for x in end])
        assert all(
            abs(q) < arb("1e-25") for q in (((A * t).exp() * v + c) - final).entries()
        )
        durations = [t]
        if not r and start[0] * end[0] * sign < 0:
            # There is one crossing. Bisection then Newton gives its time.
            lo, hi = arb(0), t
            for _ in range(10):
                mid = (lo + hi) / 2
                if ((A * mid).exp() * v)[0, 0] * start[0] > 0:
                    lo = mid
                else:
                    hi = mid
            u = (lo + hi) / 2
            for _ in range(7):
                x = (A * u).exp() * v
                u = (u - x[0, 0] / (A * x)[0, 0]).mid()
            assert 0 < u < t and abs(((A * u).exp() * v)[0, 0]) < arb("1e-50")
            durations = [u, t - u]
        for dt in durations:
            E = (A * (dt / samples)).exp()
            for _ in range(samples):
                xyz.append(
                    tuple(
                        int((x * 10**26).mid().floor().unique_fmpz())
                        for x in (v + c).entries()
                    )
                )
                v = (E * v).mid()
    if row["inv"] == -1:
        xyz += [(-x, -y, -z) for x, y, z in xyz]
    return xyz


def projection(xyz, view):
    # Positive determinant in ordered x,y,z coordinates. Keep z for depth.
    a, b, c, d, e = [
        (3, 1, 1, 9, -2),
        (5, 0, -2, 17, 3),
        (5, 0, 2, 50, 7),
        (10, 0, -3, 20, 3),
    ][view]
    return [(a * x + b * y + c * z, d * y + e * z, z) for x, y, z in xyz]


def diagram(row, samples=96, view=0):
    return integer_diagram(vertices(row, samples), view)


def integer_pd(xyz, view=0):
    """Oriented PD tuples for a closed integer polygon, in traversal order.

    Labels increase along the polygon, starting at zero on the edge after
    the first crossing visit. Each tuple lists incident edges counterclockwise
    beginning with the incoming underpass. The tuple order itself follows
    the projection sweep. The empty list encodes one crossing-free circle.
    """
    p = projection(xyz, view)
    n = len(p)
    seg = []
    for i, (x, y, z) in enumerate(p):
        X, Y, Z = p[(i + 1) % n]
        if (x, y) == (X, Y):
            raise ValueError("collapsed projection")
        a, b, _ = p[i - 1]
        if (x - a) * (Y - y) == (y - b) * (X - x) and (x - a) * (X - x) + (y - b) * (
            Y - y
        ) < 0:
            raise ValueError("adjacent overlap")
        seg.append((min(x, X), max(x, X), min(y, Y), max(y, Y), i, X - x, Y - y, Z - z))
    seg.sort()
    active = []
    events = []
    pairs = []
    for lo, hi, bot, top, i, dx, dy, dz in seg:
        active = [s for s in active if s[1] >= lo]
        x, y, z = p[i]
        for _, _, b, t, j, ux, uy, uz in active:
            if b > top or t < bot or abs(i - j) in (1, n - 1):
                continue
            X, Y, Z = p[j]
            rx, ry = X - x, Y - y
            det = dx * uy - dy * ux
            s = rx * uy - ry * ux
            r = rx * dy - ry * dx
            if det == 0:
                if s == 0:
                    raise ValueError("collinear projection")
                continue
            sign = 1 if det > 0 else -1
            den = abs(det)
            s *= sign
            r *= sign
            if not (0 <= s <= den and 0 <= r <= den):
                continue
            if s in (0, den) or r in (0, den):
                raise ValueError("vertex crossing")
            depth = (z - Z) * den + s * dz - r * uz
            if not depth:
                raise ValueError("spatial polygon intersection")
            u, v = (i, Fraction(s, den)), (j, Fraction(r, den))
            events.extend((u, v))
            pairs.append((v, u, det > 0) if depth > 0 else (u, v, det < 0))
        active.append((lo, hi, bot, top, i, dx, dy, dz))
    labels = {x: k for k, x in enumerate(sorted(events))}
    if len(labels) != len(events):
        raise ValueError("triple crossing")
    code = []
    m = len(events)
    for x, y, flip in pairs:
        u, v = labels[x], labels[y]
        code.append(((u - 1) % m, (v - 1 + flip) % m, u, (v - flip) % m))
    return code


def integer_diagram(xyz, view=0):
    """Read an integer polygon with implicit closure, preserving handedness."""
    code = integer_pd(xyz, view)
    knot = Link(code)
    if code and len(knot.link_components) != 1:
        raise ValueError("PD encoding")
    if not code:
        knot.unlinked_unknot_components = 1
    return knot
