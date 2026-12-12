"""Construct and verify an exact decimal setting and a basin box for N >= 47."""

import argparse
import json
import operator

from bounds import BETA, EXCURSION, LAMBDA, MIN_RETURNS, enclosures
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx
from verify_width import (
    advance,
    check_branch,
    col,
    enclose_saddle,
    midpoint,
    saddle_center,
    setup,
    submatrix,
)


def digits(period):
    # Resolving the width costs twice the distance exponent. Allow an
    # extra exponent to cover expansion during the forward shots.
    return 85 + 9 * (period - EXCURSION) // 10


def linear(flow, p, pb, V, W, beta, z, k):
    """Floating midpoint iteration for candidate generation only."""
    Q = midpoint(p + V * z)
    J = mat([[V[i, 0], V[i, 1], pb[i, 0]] for i in range(2)])
    for _ in range(k):
        Q, H, *_ = flow.evaluate(list(Q.entries()), beta, order=1)
        Q = midpoint(Q)
        J = midpoint(submatrix(H) * J + mat([[0, 0, H[i, 2]] for i in range(2)]))
    return midpoint(W * (Q - p)), midpoint(
        W * (J - mat([[0, 0, pb[i, 0]] for i in range(2)]))
    )


def candidate(period):
    """Multiple shooting with the terminal abscissa and initial ordinate free."""
    n = period - EXCURSION
    f, V, a, _ = setup(digits(period))
    W = V.inv()
    lam = -b(LAMBDA)
    scale = lam ** (-n)
    beta = (b(BETA) + b("2.46621e-8") * scale).mid()
    # Aim for one quarter of the expected width below the fold.
    target = (b("1.04860e-13") * scale**2).mid()
    z = [col([(a * lam ** (i - n)).mid(), 0]) for i in range(n + 1)]
    for it in range(9 + n // 20):
        p = saddle_center(f, beta)
        _, J, *_ = f.evaluate(list(p.entries()), beta, order=1)
        pb = midpoint(
            (mat([[1, 0], [0, 1]]) - submatrix(J)).inv() * col([J[0, 2], J[1, 2]])
        )
        # D acts on (du, dY, d_beta, 1) and includes each shooting defect.
        D = mat([[1, 0, 0, 0], [0, 1, 0, 0]])
        steps = []
        for i in range(n):
            new, H = linear(f, p, pb, V, W, beta, z[i], 1)
            err = midpoint(new - z[i + 1])
            A = submatrix(H)
            C = mat([[H[j, 2], err[j, 0]] for j in range(2)])
            steps.append((A, C))
            D = midpoint(A * D + mat([[0, 0, H[j, 2], err[j, 0]] for j in range(2)]))
        new, H = linear(f, p, pb, V, W, beta, z[n], EXCURSION)
        err = midpoint(new - z[0] + col([target, 0]))
        # Express du and dv as functions of (dX, dY, d_beta, 1).
        df = midpoint(mat([[1, -D[0, 1], -D[0, 2], -D[0, 3]]]) * (1 / D[0, 0]))
        dk = midpoint(mat([[0, D[1, 1], D[1, 2], D[1, 3]]]) + D[1, 0] * df)
        e1 = midpoint(mat([[H[0, 0], 0, H[0, 2], err[0, 0]]]) + H[0, 1] * dk - df)
        e2 = midpoint(mat([[H[1, 0], -1, H[1, 2], err[1, 0]]]) + H[1, 1] * dk)
        yx = (-e2[0, 0] / e2[0, 1]).mid()
        px = (e1[0, 0] + e1[0, 1] * yx).mid()
        # Approximate last row of the Newton system for P_X = 0.
        # Neither this row nor convergence of the solve enters the proof.
        system = mat(
            [
                [*e1.entries()[:3]],
                [*e2.entries()[:3]],
                [b("4.768293e12"), 0, b("-7.89367e8")],
            ]
        )
        rhs = col([-e1[0, 3], -e2[0, 3], -px])
        dx, dy, db = midpoint(system.inv() * rhs).entries()
        du = (df * col([dx, dy, db, 1]))[0, 0].mid()
        if it >= 3 and abs(px / scale) < b("1e-6") and abs(db / target) < b("1e-5"):
            step = b("2e-15") * scale
            delta = col([(df[0, 0] + df[0, 1] * yx) * step, yx * step])
            delta = midpoint(delta)
            return beta, (z[0] - delta, z[0], z[0] + delta)
        change = col([du, dy])
        for i, (A, C) in enumerate(steps):
            z[i] = midpoint(z[i] + change)
            change = midpoint(A * change + C * col([db, 1]))
        z[n] = midpoint(z[n] + change)
        beta = (beta + db).mid()
    raise ValueError("No candidate found. No interval certified.")


def verify_three(period, b0, entries):
    """Bracket the minimum, enclose a basin seed, then prove a beta tolerance."""
    f, V, a, beta0 = setup(digits(period))
    n = period - EXCURSION
    W = V.inv()
    prec = ctx.dps - 23
    scale = b(LAMBDA, "8e-99") ** (-n)
    C = b("4.7683e12")
    d = scale**2 / C
    setting = b0.str(26 + 49 * n // 100, radius=False, more=True)
    beta = b(setting)
    # A change in the rounded beta moves the saddle as well. The three
    # candidates are all interpreted relative to this new saddle.
    p, *_ = enclose_saddle(
        f, saddle_center(f, beta), beta, f"1e-{prec - 10}", inflation_floor=f"1e-{prec}"
    )
    check_branch(p, beta)
    assert abs(beta - beta0) < b("5e-14")
    _, _, width = enclosures(period)
    shots = []
    for side, entry in zip((-1, 0, 1), entries, strict=True):
        z = col([b(t.str(prec, radius=False, more=True)) for t in entry.entries()])
        u, y = z.entries()
        assert abs(y) < b("1.1e-11") and abs(u) < b("5.6e-8")
        for i in range(1, period + 1):
            z = advance(f, V, W, p, beta, z)
            if i <= n:
                assert all(abs(t) < b("5.6e-8") for t in z.entries())
            if i == n:
                x, v = z.entries()
                assert abs(x - a) < b("1.5e-17") and abs(v) < b("1.4e-13"), (x - a, v)
                if not side:
                    center = p + V * z
        U, S = z.entries()
        # Correct the incoming ordinate to the unique fixed point for
        # this X. This uses the same contraction as the uniform theorem.
        P = U - u + b(0, b(".00101") * abs(S - y))
        shots.append((x, P))
    (xl, pl), (x, pc), (xr, pr) = shots
    if xl > xr:
        xl, xr, pl, pr = xr, xl, pr, pl
    assert xl < x < xr and pl > pc < pr and pc < 0, shots
    dx = max((xr - x).abs_upper(), (x - xl).abs_upper())
    assert dx * C < b(".02") * scale
    minimum = (pc - b("4.76843e12") * dx**2 / 2).union(pc)
    assert b("-.505") < minimum / d < b("-.495"), minimum / d
    # The fold is to the right of beta. Report a near-midpoint and
    # a symmetric tolerance separately from the basin at the launch beta.
    fold = -minimum / b("2.086708").union(b("2.086789"))
    mid = (
        (beta + fold - width / 2).mid().str(26 + 49 * n // 100, radius=False, more=True)
    )
    radius = (b(".4975") * width).str(10, radius=False, more=True)
    assert b(mid) + b(radius) < beta + fold
    assert b(mid) - b(radius) > beta + fold - width
    assert 2 * b(radius) > b(".994") * width
    assert beta + width / 5 < beta + fold < beta + width * 3 / 10
    seed = [
        t.mid().str(25 + 49 * n // 100, radius=False, more=True)
        for t in center.entries()
    ]
    error = (d * b(".01")).str(8, radius=False, more=True)
    diff = W * (col([b(coord, b(error)) for coord in seed]) - center)
    assert all(abs(z) < b(".1") * d for z in diff.entries()), diff
    return {
        "N": period,
        "peaks": period * 5,
        "beta": setting,
        "x": 0,
        "y": seed[0],
        "z": seed[1],
        "section_radius": error,
        "center_beta": mid,
        "center_radius": radius,
        "width": width.str(10, more=True),
        "beta_lower": (beta + fold - width).str(prec, more=True),
        "beta_upper": (beta + fold).str(prec, more=True),
    }


def certify(period):
    if not __debug__:
        raise RuntimeError("Enable assertions for all interval checks")
    period = operator.index(period)
    if period < MIN_RETURNS:
        raise ValueError(f"Requires N >= {MIN_RETURNS}")
    with ctx.workdps(digits(period)):
        return verify_three(period, *candidate(period))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int)
    args = parser.parse_args()
    print(json.dumps(certify(args.N), indent=2))
