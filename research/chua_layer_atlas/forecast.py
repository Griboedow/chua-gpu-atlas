"""Predict a marked layer along any line in (alpha,m0,m1) using one base solution.

Input to the predictor contains only central roots. At order j the unknown
jet coefficient solves J x_j = -[s^j] F(sum_{i<j} x_i s^i, p0+s*d).
The same real augmented Jacobian J is factored once per segment. Coefficients of known
analytic expressions are estimated by a discrete Cauchy integral. No
nonlinear correction is made at the final target. Each segment starts with a single linearized correction.
"""

from decimal import Decimal, localcontext

import numpy as np
from scipy.linalg import lu_factor, lu_solve

from window import BASE, physical, unpack


def evaluate(D, U, P):
    """Complex analytic continuation of the bordered cyclic flight equations.
    U has one row per quadrature node. Transposes here never conjugate.
    """
    a, m0, m1 = P.T
    n = D.n
    beta = U[:, 3 * n]
    Z = U[:, : 3 * n].reshape(-1, n, 3)
    T = Z[:, :, 2]
    states = Z.copy()
    states[:, :, 1:] = Z[:, :, :2]
    states[:, :, 0] = D.s
    A = np.zeros((len(a), 2, 3, 3), complex)
    A[:, :, 0, 0] = -a[:, None] * (1 + np.column_stack([m0, m1]))
    A[:, :, 0, 1] = a[:, None]
    A[:, :, 1, :] = [1, -1, 1]
    A[:, :, 2, 1] = -beta[:, None]
    ii = abs(D.reg)
    L, R = np.linalg.eig(A)
    W = np.linalg.inv(R)
    E = (R[:, ii, :, :] * np.exp(T[:, :, None] * L[:, ii, :])[:, :, None, :]) @ W[
        :, ii, :, :
    ]
    eq = (
        ((m1 - m0) / (1 + m1))[:, None, None]
        * D.reg[None, :, None]
        * np.array([1.0, 0.0, -1.0])
    )
    rel = (E @ (states - eq)[..., None])[..., 0]
    force = (A[:, ii, :, :] @ rel[..., None])[..., 0]
    f = rel + eq - np.roll(states, -1, axis=1) * D.mult[None, :, None]
    if U.shape[1] == 3 * n + 1:
        return f.reshape(len(a), -1)
    V = U[:, 3 * n + 1 :].reshape(-1, n, 3)
    vectors = V.copy()
    vectors[:, :, 1:] = V[:, :, :2]
    vectors[:, :, 0] = 0
    g = (
        (E @ vectors[..., None])[..., 0]
        + force * V[:, :, 2:3]
        - np.roll(vectors, -1, axis=1) * D.multl[None, :, None]
    )
    return np.column_stack(
        (f.reshape(len(a), -1), g.reshape(len(a), -1), ((V**2).sum((1, 2)) - 1) / 2)
    )


def advance(D, w, direction, order, nodes, radius):
    base = D.params
    fixed = len(direction) == 4
    if fixed:
        f, J = D.basic(w)
        J = J[:, :-1]
    else:
        f, J = D.full(w)
    if np.linalg.norm(f, np.inf) > 1.0e-7:
        raise ValueError("Input solution requires refinement at the base")
    lu = lu_factor(J)
    # One correction at s=0 to suppress rounding in the seed.
    w = w.copy()
    w[: len(f)] -= lu_solve(lu, f)
    h = [w.copy()]
    if nodes <= 2 * order:
        raise ValueError("Use more than twice the order in quadrature nodes")
    s = radius * np.exp((np.arange(nodes) + 0.5) * (2j * np.pi / nodes))
    U = np.tile(w, (nodes, 1)).astype(complex)
    P = np.array(base)[None, :] + s[:, None] * np.array(direction[:3])
    if fixed:
        U[:, -1] += s * direction[-1]
    for j in range(1, order + 1):
        r = evaluate(D, U, P)
        if not np.isfinite(r).all():
            raise ValueError("Taylor coefficients overflowed")
        c = (r / s[:, None] ** j).mean(axis=0).real
        v = lu_solve(lu, -c)
        if fixed:
            v = np.r_[v, direction[-1] if j == 1 else 0.0]
        h.append(v)
        U += v[None, :] * (s**j)[:, None]
    return np.array(h)


def forecast(row, direction, order=10, nodes=32, radius=1.1, steps=1):
    """Three increments predict the marker. Four prescribe beta as well."""
    if steps < 1 or order < 1 or len(direction) not in (3, 4):
        raise ValueError("Positive steps and order and 3 or 4 increments required")
    fixed = len(direction) == 4
    D, x = unpack(row)
    base = np.asarray(
        row.get(
            "params", np.array(BASE) + np.array(row.get("offsets", [0] * 3), float)
        ),
        float,
    )
    D.params = tuple(base)
    D.lam = float(row.get("mark", D.lam))
    D.multl = D.mult.copy()
    D.multl[-1] = D.inv * D.lam
    w = x if fixed else D.extend(x)
    loc = 3 * D.n
    delta = np.array(direction, dtype=float) / steps
    for i in range(steps):
        D.params = tuple(base + i * delta[:3])
        h = advance(D, w, delta, order, nodes, radius)
        w = h.sum(axis=0)
    D.params = tuple(base + np.array(direction[:3], float))
    residual = np.linalg.norm((D.basic(w) if fixed else D.full(w))[0], np.inf)
    if not np.isfinite(w).all() or not np.isfinite(residual):
        raise ValueError("Nonfinite forecast")
    T, K = physical(D, w[: loc + 1])
    out = {
        "id": row.get("id", "cycle"),
        "regions": row["regions"],
        "inv": row["inv"],
        "states": np.c_[D.s, w[D.z], w[D.z + 1]].tolist(),
        "t": w[D.z + 2].tolist(),
        "period": T,
        "beta": w[loc],
        "params": list(D.params),
        "steps": steps,
        "order": order,
        "residual": residual,
        "last_term": max(abs(h[-1])),
        "peaks": K,
    }
    if "offsets" not in row and "params" not in row:
        out["offsets"] = list(direction[:3])
    if fixed:
        # Keep the actual requested decimal target even below one float ULP.
        u, v = Decimal(str(row["beta"])), Decimal(str(direction[3]))
        with localcontext() as dc:
            dc.prec = (
                max(u.adjusted(), v.adjusted())
                - min(u.as_tuple().exponent, v.as_tuple().exponent)
                + 4
            )
            out["beta"] = str(u + v)
    else:
        out["mark"] = D.lam
    return out


def predict(row, direction, limit=64, **options):
    steps = 1
    while steps <= limit:
        try:
            out = forecast(row, direction, steps=steps, **options)
            if out["residual"] < 1e-8 and out["last_term"] < 1e-8:
                return out
        except (ValueError, np.linalg.LinAlgError, FloatingPointError):
            pass
        steps *= 2
    raise ValueError("Unresolved Taylor forecast for " + row.get("id", "cycle"))
