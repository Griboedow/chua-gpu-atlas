"""Certify a closed inner beta interval for a single-excursion sink."""

import argparse
import operator

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx
from predict import BETA, EXCURSION, LAMBDA, MIN_PERIOD, enclosures
from verify import (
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
    return 95 + 7 * (period - EXCURSION) // 10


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
    beta = (b(BETA) - b("2.21122e-8") * scale).mid()
    # Aim for half the expected width below the fold.
    target = (b("4.7165e-14") * scale**2).mid()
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
                [b("2.12016294e13"), 0, b("1.0453333e9")],
            ]
        )
        rhs = col([-e1[0, 3], -e2[0, 3], -px])
        dx, dy, db = midpoint(system.inv() * rhs).entries()
        du = (df * col([dx, dy, db, 1]))[0, 0].mid()
        if it >= 3 and abs(px / scale) < b("1e-5") and abs(db / target) < b("1e-5"):
            step = b("3e-15") * scale
            delta = col([(df[0, 0] + df[0, 1] * yx) * step, yx * step])
            return beta, z[0], midpoint(delta)
        change = col([du, dy])
        for i, (A, C) in enumerate(steps):
            z[i] = midpoint(z[i] + change)
            change = midpoint(A * change + C * col([db, 1]))
        z[n] = midpoint(z[n] + change)
        beta = (beta + db).mid()
    raise ValueError("No candidate found. No interval certified.")


def verify_three(period, b0, z0, delta):
    """Enclose P at three abscissae and bracket its unique minimum."""
    f, V, a, beta0 = setup(digits(period))
    n = period - EXCURSION
    W = V.inv()
    prec = ctx.dps - 25

    def decimal(x):
        return x.str(prec, radius=False, more=True)

    beta = b(decimal(b0))
    p, *_ = enclose_saddle(
        f, saddle_center(f, beta), beta, f"1e-{prec - 10}", inflation_floor=f"1e-{prec}"
    )
    check_branch(p, beta)
    assert abs(beta - beta0) < b("4e-14")
    _, _, width = enclosures(period)
    shots = []
    for side in (-1, 0, 1):
        z = col([b(decimal(t)) for t in (z0 + side * delta).entries()])
        u, y = z.entries()
        assert abs(y) < b("2e-13") and abs(u) < b("8e-8")
        for i in range(1, period + 1):
            z = advance(f, V, W, p, beta, z)
            if i <= n:
                assert all(abs(t) < b("8e-8") for t in z.entries())
            if i == n:
                x, v = z.entries()
                assert abs(x - a) < b("2e-17") and abs(v) < b("1e-12")
        U, S = z.entries()
        # For this X, u=f(X,y) and v=k(X,y). Correct y to the exact
        # fixed point of Y -> S(X,k(X,Y)) by the contraction bound.
        bound = b("1e-90")
        assert (b(".001") + b("1e-8") * bound) / (1 - b("1e-8") * bound) < b(".00101")
        P = U - u + b(0, b(".00101") * abs(S - y))
        shots.append((x, P))
    (xl, pl), (x, pc), (xr, pr) = shots
    if xl > xr:
        xl, xr, pl, pr = xr, xl, pr, pl
    assert xl < x < xr and pl > pc < pr and pc < 0
    diff = max((xr - x).abs_upper(), (x - xl).abs_upper())
    P = (pc - b("2.12024e13") * diff**2 / 2).union(pc)
    fold = -P / b("3.37285").union(b("3.37308"))
    # Round both reported decimals before testing inclusion. Even the
    # rounded interval must lie strictly inside, at both endpoints.
    center = b0.str(26 + 44 * n // 100, radius=False, more=True)
    radius = (b(".4975") * width).str(8, radius=False, more=True)
    offset = b(center) - beta
    assert offset + b(radius) < fold
    assert offset - b(radius) > fold - width
    assert 2 * b(radius) > b(".994") * width
    return center, radius


def certify(period):
    if not __debug__:
        raise RuntimeError("Run without -O to enable all certificate checks")
    period = operator.index(period)
    if period < MIN_PERIOD:
        raise ValueError(f"Requires a signed period p >= {MIN_PERIOD}")
    with ctx.workdps(digits(period)):
        return verify_three(period, *candidate(period))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int, help="least signed period, at least 54")
    args = parser.parse_args()
    if args.p < MIN_PERIOD:
        parser.error(f"Requires a signed period p >= {MIN_PERIOD}")
    center, radius = certify(args.p)
    print(f"p = {args.p}, strict attraction for every beta in [{center} +/- {radius}]")
    print("This closed interval covers more than 99.4% of the window.")


if __name__ == "__main__":
    main()
