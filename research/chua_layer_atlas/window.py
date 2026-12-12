"""Follow a Chua cycle to its first numerical stability loss on each side.

This is sampled continuation with floating-point event refinement. No
claim of certified connectedness or of exhaustive window enumeration.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm_frechet, solve

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_peak_search"))
from shooting import Solve, flight_checks

BASE = (9.0, -8 / 7, -5 / 7)


def unpack(row):
    t = np.array(row["t"], float)
    states = np.array(row["states"], float)
    reg = np.array(row["regions"], int)
    inv = int(row["inv"])
    if (
        t.ndim != 1
        or states.shape != (len(t), 3)
        or reg.shape != t.shape
        or np.any(t <= 0)
    ):
        raise ValueError("incompatible flight data")
    if (
        inv not in [-1, 1]
        or len(t) % 2
        or len(t) < 2
        or np.any(abs(reg[::2]) != 1)
        or np.any(reg[1::2] != 0)
    ):
        raise ValueError("invalid exterior / central sequence")
    if not np.all(states[:, 0] == np.repeat(reg[::2], 2)):
        raise ValueError("incorrect switching plane")
    D = Solve((reg, states[:, 0].astype(int), t, inv))
    x = np.r_[np.c_[states[:, 1:], t].ravel(), float(row["beta"])]
    if not np.all(np.isfinite(x)):
        raise ValueError("nonfinite flight data")
    return D, x


def physical(D, x):
    # flight_checks normally applies the companion test at the initial
    # marked multiplier. Along a branch the three Schur tests replace it.
    old = D.lam
    try:
        D.lam = np.inf
        return flight_checks(D, x)
    finally:
        D.lam = old


def parameter_columns(D, x, a, e, y):
    # Last axis is alpha, m0, m1. Differentiate the local exponentials.
    alpha, m0, m1 = D.params
    outer = D.reg != 0
    da = np.zeros((D.n, 3, 3, 3))
    da[:, 0, 0, 0] = -1 - np.where(outer, m1, m0)
    da[:, 0, 1, 0] = 1.0
    da[~outer, 0, 0, 1] = -alpha
    da[outer, 0, 0, 2] = -alpha
    dc = np.zeros((D.n, 3, 3))
    dc[:, 0, 1] = -D.reg / (1 + m1)
    dc[:, 0, 2] = D.reg * (1 + m0) / (1 + m1) ** 2
    dc[:, 2] = -dc[:, 0]
    duration = x[2:-1:3, None, None, None]
    de = expm_frechet(
        a[:, None] * duration, np.moveaxis(da, -1, 1) * duration, compute_expm=False
    )
    de = np.moveaxis(de, 1, -1)
    start = np.c_[D.s, x[D.z], x[D.z + 1]]
    start -= D.reg[:, None] * (m1 - m0) / (1 + m1) * np.array([1.0, 0.0, -1.0])
    dy = np.einsum("nijk,nj->nik", de, start) - e @ dc
    df = np.einsum("nijk,nj->nik", da, y) + a @ dy
    return (dy + dc).reshape(-1, 3), de, df, da[:, 0, 0]


def spectrum(D, x, with_params=False):
    """Trace and signed determinant of the transverse return and their gradients."""
    g, j, _, a, e, eb, q, y, f = D.basic(x, True)
    if np.min(abs(f[:, 0])) < 1e-8:
        raise ValueError("grazing")
    v = f[:, 1:] / f[:, :1]
    p = e[:, 1:, 1:] - v[:, :, None] * e[:, :1, 1:]
    # Local variables are y_i,z_i,t_i,beta. Differentiate the event projection.
    df = a @ np.concatenate([e[:, :, 1:], f[:, :, None], q[:, :, None]], axis=-1)
    df[:, 2, 3] -= y[:, 1]
    derivatives = [(2, a @ e), (3, eb)]
    if with_params:
        jp, ep, fp, dr = parameter_columns(D, x, a, e, y)
        df = np.concatenate((df, fp), axis=-1)
        j = np.column_stack([j, jp])
        derivatives.extend((i + 4, ep[:, :, :, i]) for i in range(3))
    dv = (df[:, 1:, :] - v[:, :, None] * df[:, :1, :]) / f[:, :1, None]
    dp = -dv[:, :, None, :] * e[:, :1, 1:, None]
    for k, de in derivatives:
        dp[:, :, :, k] += de[:, 1:, 1:] - v[:, :, None] * de[:, :1, 1:]
    front = [np.eye(2)]
    for m in p:
        front.append(m @ front[-1])
    tr = D.inv * np.trace(front[-1])
    weights = np.empty_like(p)
    back = D.inv * np.eye(2)
    for i in reversed(range(D.n)):
        weights[i] = (front[i] @ back).T
        back = back @ p[i]
    grad = np.einsum("ijk,ijkl->il", weights, dp)
    dtr = np.r_[grad[:, :3].ravel(), np.sum(grad[:, 3:], axis=0)]
    rates = np.trace(a, axis1=-2, axis2=-1)
    det = D.inv * np.exp(rates @ x[2:-1:3])
    ddet = np.zeros_like(x)
    ddet[2:-1:3] = det * rates
    if with_params:
        ddet = np.r_[ddet, det * (x[2:-1:3] @ dr)]
    return g, j, tr, det, dtr, ddet


def augmented(D, x, mark, with_params=False):
    g, j, tr, det, dtr, ddet = spectrum(D, x, with_params)
    last, grad = (
        (tr - mark - det / mark, dtr - ddet / mark) if mark else (det - 1, ddet)
    )
    return np.r_[g, last], np.vstack([j, grad])


def slope(D, x, mark):
    """Implicit beta derivatives in the order alpha, m0, m1."""
    _, jac = augmented(D, x, mark, True)
    deriv = solve(jac[:, :-3], -jac[:, -3:])
    return deriv[-1].tolist()


def marker(D, x, params, mesh=1):
    """Continue the supplied marker in circuit parameters with a tangent predictor."""
    source = np.asarray(D.params)
    direction = np.asarray(params) - source
    M = D.lam
    initial = x
    x = correct(D, x, lambda u: augmented(D, u, M))
    if max(abs(x - initial)) > 1.0e-6:
        raise ValueError("initial point is not a multiplier marker")
    flight_checks(D, x)
    if not direction.any():
        return x
    a = 0.0
    h = min(1.0, 0.001 / (mesh * max(abs(direction))))
    for _ in range(500):
        h = min(1 - a, h)
        if h < 1e-8:
            raise ValueError("marker step underflow")
        p = source + direction * a
        D.params = p
        _, H = augmented(D, x, M)
        dv = 1e-6 / max(abs(direction))
        D.params = p + direction * dv
        f = augmented(D, x, M)[0]
        D.params = p - direction * dv
        delta = solve(H, (augmented(D, x, M)[0] - f) / (2 * dv)) * h
        shrink = min(1.0, 0.005 / (mesh * max(1e-30, np.max(abs(delta)))))
        h *= shrink
        delta *= shrink
        D.params = source + (a + h) * direction
        try:
            y = correct(D, x + delta, lambda u: augmented(D, u, M))
            if np.linalg.norm(y - x - delta) > max(1e-9, 0.15 * np.linalg.norm(delta)):
                raise ValueError("marker jump")
            flight_checks(D, y)
        except (ValueError, np.linalg.LinAlgError):
            h /= 2
            continue
        x = y
        a += h
        if a >= 1 - 1e-12:
            return x
        h *= 1.6
    raise ValueError("marker cannot be followed")


def correct(D, guess, fun):
    x = guess.copy()
    for _ in range(12):
        f, H = fun(x)
        dx = solve(H, -f)
        if max(abs(x - guess)) > 0.03 or max(abs(dx)) > 0.03:
            raise ValueError("large Newton correction")
        if max(abs(dx)) < 2e-11 and max(abs(f[:-1])) < 1e-10 and abs(f[-1]) < 2e-6:
            return x + dx
        x += dx
    raise ValueError("correction failed")


def local(D, x):
    # Jacobian kernel gives the arclength tangent. Interior regular cycles
    # are graphs over beta, though the slope can grow near a fold.
    g, J, tr, det, dtr, ddet = spectrum(D, x)
    if max(abs(g)) > 1.0e-9:
        raise ValueError("bad closure")
    t = np.r_[solve(J[:, :-1], -J[:, -1]), 1.0]
    t /= np.linalg.norm(t)
    return (
        t,
        np.array([1 - tr + det, 1 + tr + det, 1 - det]),
        np.array([ddet - dtr, ddet + dtr, -ddet]) @ t,
    )


def step(D, x, t, h):
    guess = x + t * h

    def fun(z):
        f, j = D.basic(z)
        return np.r_[f, t @ (z - guess)], np.vstack([j, t])

    y = correct(D, guess, fun)
    if np.linalg.norm(y - guess) > 0.05 * abs(h):
        raise ValueError("large normal correction")
    return y


def rates(D, x, mark):
    # Unit arclength tangent and absolute derivative of the active Schur
    # margin. The bordered matrix stays regular at simple folds.
    _, H = augmented(D, x, mark)
    t = solve(H, np.eye(1, len(x), len(x) - 1).ravel())
    speed = 1 / np.linalg.norm(t)
    t *= speed
    if mark != 1:
        return float(speed), None
    # At a fold beta'=0. Differentiate F=0 twice along the curve to find
    # the quadratic coefficient beta'' in Euclidean arclength.
    if abs(t[-1]) > 1.0e-6:
        raise ValueError("unresolved fold tangent")
    _, J, _, a, e, _, _, _, f = D.basic(x, True)
    variations = t[:-1].reshape(-1, 3)
    dt = variations[:, 2, None]
    dstart = (e[:, :, 1:] @ variations[:, :2, None])[:, :, 0]
    rhs = (a @ ((2 * dstart + dt * f) * dt)[:, :, None]).ravel()
    acceleration = solve(np.vstack([J, t]), -np.r_[rhs, 0])
    return float(speed), float(acceleration[-1])


def event(D, mark, x, gradient):
    _g, _j, tr, det, _dt, _dd = spectrum(D, x)
    T, k = physical(D, x)
    err = abs(tr - mark - det / mark) if mark else abs(det - 1)
    if err > 1e-5 or (mark and abs(det) >= 1.0) or (not mark and abs(tr) >= 2):
        raise ValueError("unresolved spectral event")
    kind = {
        1: "unit",
        -1: "minus_unit" if D.inv == 1 else "half_minus_unit",
        0: "complex_pair",
    }[mark]
    rate, curvature = rates(D, x, mark)
    return {
        "beta": float(x[-1]),
        "period": float(T),
        "peaks": int(k),
        "event": kind,
        "abs_margin_rate": rate,
        "fold_curvature": curvature,
        "mark": mark,
        "trace": float(tr),
        "det": float(det),
        "gradient": slope(D, x, mark) if gradient else None,
    }


def pack_root(D, p, name, mark, fmt=float):
    return {
        "id": str(name) + {1: "+", -1: "-", 0: "*"}[mark],
        "mark": mark,
        "inv": int(D.inv),
        "beta": fmt(p[-1]),
        "regions": D.reg.tolist(),
        "t": [fmt(u) for u in p[2:-1:3]],
        "states": [
            [int(s), fmt(p[3 * i]), fmt(p[3 * i + 1])] for i, s in enumerate(D.s)
        ],
    }


def trial(D, x, t, h, sign, marg, dm, mesh):
    y = step(D, x, t, sign * h)
    tn, new, dn = local(D, y)
    if t @ tn < 0:
        tn, dn = -tn, -dn
    if max(abs(new - marg)) * mesh > 0.17 or max(abs(dn - dm)) * h * mesh > 0.06:
        raise ValueError("spectral jump")
    # A local minimum can conceal two crossings in a single step.
    turns = (sign * dm < 0) & (sign * dn > 0)
    if np.any(turns & (np.minimum(marg, new) <= h * (abs(dm) + abs(dn)) + 1e-10)):
        raise ValueError("unresolved tangency")
    physical(D, y)
    return y, tn, new, dn


def walk(D, start, sign, gradient, mesh, root_name):
    x = start
    t, marg, dm = local(D, x)
    if min(marg) <= 0:
        raise ValueError("unstable marker")
    h = 0.002 / mesh
    for i in range(1000):
        h = min(h, 0.002 / mesh, 0.12 / (mesh * max(abs(dm))))
        h = max(1e-11, h)

        try:
            y, tn, new, dn = trial(D, x, t, h, sign, marg, dm, mesh)
        except (ValueError, np.linalg.LinAlgError):
            if h <= 2.0e-11:
                raise
            h /= 2
            continue

        if min(new) <= 0.0:
            mask = np.flatnonzero(new <= 0)
            if len(mask) != 1:
                raise ValueError("multiple spectral events")
            j = mask[0]
            m = [1, -1, 0][j]
            r = marg[j] / (marg[j] - new[j])
            root = correct(D, x + (y - x) * r, lambda z, m=m: augmented(D, z, m))
            s = sign * (t @ (root - x))
            if not (-1.0e-10 <= s <= h + 1e-10):
                raise ValueError("event outside bracket")
            ep = event(D, m, root, gradient)
            ep.update(steps=i + 1)
            if root_name is not None:
                ep["root"] = pack_root(D, root, root_name, m)
            return ep
        if sign * (y[-1] - x[-1]) < -5e-12 or tn[-1] < 0:
            raise ValueError("nonmonotone beta")
        x, t, marg, dm = y, tn, new, dn
        h *= 1.6
    raise ValueError("too many steps")


def window(row, params=BASE, *, gradient=True, mesh=1, roots=False):
    """Numerically bracket a base-slice marker on a chosen circuit slice.

    Raise ValueError on an unresolved flight, grazing, or ambiguous step.
    Double mesh for a convergence check. Gradients are in alpha,m0,m1 order.
    """
    if not np.isfinite(mesh) or mesh < 1:
        raise ValueError("invalid mesh")
    params = np.asarray(params, dtype=float)
    if params.shape != (3,) or not np.isfinite(params).all():
        raise ValueError("expected alpha, m0, m1")
    D, x = unpack(row)
    x = marker(D, x, params, mesh)
    T, k = flight_checks(D, x)
    out = {
        "id": row.get("id"),
        "beta": float(x[-1]),
        "period": float(T),
        "peaks": int(k),
        "gradient": slope(D, x, D.lam) if gradient else None,
    }
    name = row.get("id", "cycle") if roots else None
    a = walk(D, x, -1, gradient, mesh, name)
    b = walk(D, x, 1, gradient, mesh, name)
    if not a["beta"] < x[-1] < b["beta"]:
        raise ValueError("endpoints do not bracket marker")
    if b["beta"] - a["beta"] < 1e-11:
        raise ValueError(
            "width below numerical resolution, use narrow_window on the base slice"
        )
    dw = [y - x for x, y in zip(a["gradient"], b["gradient"])] if gradient else None
    return dict(
        out,
        lower=a,
        upper=b,
        width=b["beta"] - a["beta"],
        width_gradient=dw,
        status="numerical",
    )
