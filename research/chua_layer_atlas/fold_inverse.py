"""Bound the two local inverse branches of a folded multiplier marker."""

import argparse
import json

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from approach import SHIFT
from fold import jet, model, verify_flights
from validate import data, identity, norm


def refine(y, beta, args):
    for _ in range(10):
        F, J, _, _ = model(y, beta, *args)
        if norm(F) < b("1e-90"):
            return y
        d = J.mid().solve(F.mid())
        y = [(v - u).mid() for v, u in zip(y, d.entries())]
    raise ArithmeticError("cannot refine the inverse graph")


def graph(y, B, r, args):
    """Enclose the graph on a small interval around the stationary point."""
    Y = [u + b(0, r) for u in y]
    F, _, _, _ = model(y, B, *args)
    _, J, gb, _ = model(Y, B, *args)
    C = J.mid().inv().mid()
    assert norm(C * F) / b(r) + norm(identity(len(y)) - C * J) < 1
    v = J.solve(-gb).entries()
    assert all(x.is_finite() for x in v)
    return Y, v


def anchor(row, args):
    # The previously reported beta is a seed. Prove stationarity again.
    beta = b("14.554606941008952738810197079678318420266740324274562540").mid()
    y = [b(str(v)).mid() for X, t in zip(row["states"], row["t"]) for v in [*X[1:], t]]
    y = refine(y + [b(0)], beta, args)
    B = beta + b(0, "1e-45")
    Y, V = graph(y, B, "1e-31", args)
    for sign in (-1, 1):
        x = (beta + sign * b("1e-45")).mid()
        assert B.contains(x) and sign * (x - beta) > 0
        U, v = graph(refine(y, x, args), x, "1e-80", args)
        assert all(abs(q - z).abs_upper() < b("1e-31") for q, z in zip(U, y))
        assert sign * v[-1] < 0
    assert V[-1].contains(0)
    V[-1] = b(0)
    return Y, V, B


def inverse(row):
    """Prove existence, monotonicity and two-sided quadratic bounds."""
    if not __debug__:
        raise RuntimeError("interval verification requires assertions")
    word, s = data(row)
    assert s == 1
    with ctx.workdps(130):
        args = word, s, b(-1) / 2, [b(x) for x in SHIFT]
        y, v, beta = anchor(row, args)
        n = len(y)
        H = b(0, "1e-12")
        r = b(21000)
        B = beta + H
        Y = [u + x * H + b(0, r) * H * H for u, x in zip(y, v)]
        _, J, _, D = model(Y, B, *args)
        C = J.mid().inv().mid()
        E = identity(n) - C * J
        q = norm(E)
        assert q < 1 and 0 < D < b("0.5")

        def quadratic(velocity):
            _, result = jet(Y, B, velocity, b(1), *args)
            assert all(x.is_finite() for x in result.entries())
            return result

        def cube(radius):
            return mat(n, 1, [b(0, radius)] * n)

        # For t = beta - beta*, y(t) = y* + t v + t^2 z.
        g = quadratic(v)
        center = -C * g
        ratio = norm(center) / r + q
        assert ratio < 1
        Z = center + E * cube(r)
        curvature = Z[n - 1, 0]
        assert -19300 < curvature < -18700

        # Polarization encloses the mixed derivative along the chord.
        # Solve for (y'(t) - v) / t with a preconditioned norm bound.
        dz = [H * z * b("0.5") for z in Z.entries()]
        plus = quadratic([x + u for x, u in zip(v, dz)])
        minus = quadratic([x - u for x, u in zip(v, dz)])
        d = C * (minus - 2 * g - plus)
        w = d + E * cube(norm(d) / (1 - q))
        slope = w[n - 1, 0]
        assert slope < 0
        peaks = verify_flights(Y, B, word, s, args[-1])
        assert peaks == 14
        return {
            "id": row["id"],
            "direction": SHIFT,
            "stationary_beta": beta.str(47),
            "stationary_fraction": y[-1].str(32),
            "beta_radius": "1e-12",
            "ratio_upper": ratio.upper().str(8),
            "quadratic_coefficient": curvature.str(10),
            "slope_over_delta_beta": slope.str(10),
            "peaks": peaks,
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=argparse.FileType("r"))
    args = parser.parse_args()
    (row,) = [r for r in json.load(args.input) if r["id"] == "word14_23"]
    print(json.dumps(inverse(row), indent=2))
