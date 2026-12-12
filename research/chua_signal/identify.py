"""Estimate a three-segment Chua circuit from one calibrated voltage trace."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.signal import correlate, lfilter

NAMES = ("alpha", "beta", "gamma", "m0", "m1")


def coefficients(p):
    alpha, beta, gamma, m0, m1 = p
    a = alpha * (1 + m1)
    b = alpha * (m0 - m1)
    c, d = 1 + gamma, beta + gamma
    return np.array([a + c, d + a * c - alpha, a * d - alpha * gamma, b, b * c, b * d])


def parameters(coeff):
    A, B, _C, b, bc, bd = coeff
    if abs(b) < 1e-10:
        raise ValueError("No resolvable diode slope change.")
    c, d = bc / b, bd / b
    a = A - c
    gamma = c - 1
    alpha = d + a * c - B
    if alpha <= 0 or d - gamma <= 0:
        raise ValueError("Nonphysical initial fit. Check sampling, noise and units.")
    return np.array([alpha, d - gamma, gamma, (a + b) / alpha - 1, a / alpha - 1])


def weak(t, x):
    # Uniform quadrature on a voltage interpolant. Clip after interpolation
    # to retain the estimated crossing location inside each sample interval.
    duration = t[-1] - t[0]
    n = 4 * (len(t) - 1)
    grid = np.linspace(t[0], t[-1], n + 1)
    h = duration / n
    v = CubicSpline(t, x)(grid)
    u = v.clip(-1, 1)
    phi = np.polynomial.Polynomial([1, 0, -1]) ** 6
    rows = []
    for scale in [0.8, 1.3, 1.9, 2.7]:
        radius = min(round(scale / h), int(n * scale / 6))
        if radius < 20:
            continue
        r = radius * h
        z = np.linspace(-1, 1, 2 * radius + 1)
        stride = max(1, round(0.06 / h), n // 5000)
        kernels = [(-r) ** (-j) * phi.deriv(j)(z) for j in range(4)]

        def integral(a, k, kernels=kernels, stride=stride):
            return correlate(a, kernels[k], mode="valid")[::stride]

        row = np.column_stack(
            [integral(a, k) for a in (v, u) for k in (2, 1, 0)] + [-integral(v, 3)]
        )
        rows.append(row / np.linalg.norm(kernels[3]))
    if not rows:
        raise ValueError(
            "Insufficient samples in a test window. Use a smaller time step."
        )
    return np.vstack(rows)


def fit(t, x):
    t = np.asarray(t, dtype=float)
    x = np.asarray(x, dtype=float)
    if t.ndim != 1 or t.shape != x.shape or len(x) < 80:
        raise ValueError("Supply at least 80 paired time and voltage samples.")
    if (
        not np.isfinite(t).all()
        or not np.isfinite(x).all()
        or not np.all(np.diff(t) > 0)
    ):
        raise ValueError("Use finite samples in strictly increasing time order.")
    if not (x.min() < 1 < x.max() or x.min() < -1 < x.max()):
        raise ValueError("No detected crossing of x = 1 or x = -1.")
    step = (t[-1] - t[0]) / (len(t) - 1)
    if np.max(np.abs(np.diff(t) - step)) > 1e-6 * step:
        raise ValueError("Use uniformly sampled data.")
    t = np.linspace(0, t[-1] - t[0], len(t))
    W = weak(t, x)
    A, b = W[:, :6], W[:, 6]
    scale = np.linalg.norm(A, axis=0)
    if scale.min() <= 0:
        raise ValueError("Missing excitation.")
    coef, _, rank, s = np.linalg.lstsq(A / scale, b, rcond=1e-10)
    if rank != 6:
        raise ValueError("The measured trace does not resolve six coefficients.")
    # Initialize the nonlinear projection with the six-coefficient estimate.
    # A spectral start helps when that linear problem is poorly conditioned.
    starts = []
    try:
        p0 = parameters(coef / scale)
        starts.append([p0[1], max(0, p0[2])])
    except ValueError:
        pass
    if not starts or s[0] / s[-1] > 1000:
        spectrum = np.abs(np.fft.rfft(x - x.mean()))
        omega = 2 * np.pi * np.fft.rfftfreq(len(x), step)
        lead = omega[np.argmax(omega * spectrum)]
        starts.append([max(1e-3, 1.3 * lead**2), 0.0])
    profile = driven(t, x)
    candidates = []
    for seed in starts:
        result = least_squares(
            profile,
            seed,
            x_scale="jac",
            bounds=([1e-10, 0], np.inf),
            ftol=1e-11,
            xtol=1e-12,
            gtol=1e-11,
            max_nfev=100,
        )
        if result.success:
            p, states, rel = profile(result.x, True)
            if np.isfinite(p).all() and p[0] > 0 and abs(p[3] - p[4]) > 1e-9:
                candidates.append((rel, p, states))
    if not candidates or np.linalg.norm(b) == 0:
        raise ValueError("No resolved physical fit. Check sampling, noise and units.")
    rel, p, states = min(candidates, key=lambda row: row[0])
    weak_error = np.linalg.norm(A @ coefficients(p) - b) / np.linalg.norm(b)
    if not np.isfinite([rel, weak_error]).all() or not np.isfinite(states).all():
        raise ValueError("Fit exceeded numerical range.")
    diagnostics = {
        "weak_condition": float(s[0] / s[-1]),
        "weak_relative_residual": float(weak_error),
        "integral_relative_residual": float(rel),
    }
    return dict(zip(NAMES, p.tolist())), states, diagnostics


def driven(t, x):
    """Build the exact linear subsystem response to the voltage spline."""
    n = len(x) - 1
    grid = np.linspace(0, t[-1] - t[0], n + 1)
    h = grid[-1] / n
    v = x
    spline = CubicSpline(grid, v)
    drives = spline.c[::-1].T * [1, 1, 2, 6]
    X = spline.antiderivative()(grid)
    # Integrate the clipped spline, subdividing intervals at each crossing.
    changes = np.unique(
        np.r_[
            grid,
            spline.solve(-1, extrapolate=False),
            spline.solve(1, extrapolate=False),
        ]
    )
    changes = changes[np.isfinite(changes)]
    mid = spline((changes[1:] + changes[:-1]) / 2)
    U = np.diff(spline.antiderivative()(changes))
    hits = np.abs(mid) > 1
    U[hits] = np.diff(changes)[hits] * np.sign(mid[hits])
    U = np.r_[0, U.cumsum()][np.searchsorted(changes, grid)]

    def yz(bg):
        beta, gamma = bg
        # The augmented state is (y,z,int y, x,x',x'',x''').
        B = np.zeros((7, 7))
        B[0, [0, 1, 3]] = [-1, 1, 1]
        B[1, :2] = [-beta, -gamma]
        B[2, 0] = 1
        B[3, 4] = B[4, 5] = B[5, 6] = 1
        E = expm(h * B)
        M = E[:2, :2]
        forcing = drives @ E[:3, 3:].T
        den = [1, -np.trace(M), np.linalg.det(M)]
        out = np.zeros((n + 1, 2, 3))
        out[0, :, 1:] = np.eye(2)
        for k in range(2):
            j = 1 - k
            w = forcing[:, k].copy()
            w[1:] += M[k, j] * forcing[:-1, j] - M[j, j] * forcing[:-1, k]
            out[1:, k, 0] = lfilter([1], den, w)
            out[1:, k, 1:] = lfilter(
                [1],
                den,
                np.zeros((n, 2)),
                axis=0,
                zi=np.array([M[k], -np.linalg.det(M) * np.eye(2)[k]]),
            )[0]
        area = out[:-1, 0, :] * E[2, 0] + out[:-1, 1, :] * E[2, 1]
        area[:, 0] += forcing[:, 2]
        return out, np.vstack([np.zeros((1, 3)), area.cumsum(axis=0)])

    # Smooth shifted differences with a short box average.
    width = max(1, min(n // 20, round(0.16 / h)))
    lag = max(1, min(n // 10, round(0.33 / h)))

    def diff(a):
        sums = np.cumsum(a[lag:] - a[:-lag], axis=0)
        return (sums[width:] - sums[:-width]) / width

    observed = diff(v)
    inputs = diff(np.column_stack([-X, -U]))

    def residual(bg, values=False):
        states, area = yz(bg)
        matrix = np.column_stack([diff(area), inputs])
        sol = np.linalg.lstsq(matrix, observed, rcond=None)[0]
        r = matrix @ sol - observed
        if not values:
            return r
        if sol[0] <= 0 or np.linalg.norm(observed) == 0:
            return np.full(5, np.nan), None, np.inf
        alpha, _y0, _z0, a, b = sol
        p = np.array([alpha, *bg, (a + b) / alpha - 1, a / alpha - 1])
        return (
            p,
            states @ (sol[:3] / alpha),
            np.linalg.norm(r) / np.linalg.norm(observed),
        )

    return residual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="CSV with t,x columns in model units")
    parser.add_argument(
        "--states", type=Path, help="Save the fitted state history to a new CSV"
    )
    args = parser.parse_args()
    try:
        with args.csv.open(encoding="utf-8-sig", newline="") as f:
            pairs = [(float(row["t"]), float(row["x"])) for row in csv.DictReader(f)]
        if not pairs:
            raise ValueError("The CSV is empty.")
        t, x = np.asarray(pairs).T
        p, yz, diagnostics = fit(t, x)
        if args.states:
            with args.states.open("x", encoding="utf-8", newline="") as f:
                np.savetxt(
                    f,
                    np.column_stack([t, x, yz]),
                    header="t,x,y,z",
                    comments="",
                    delimiter=",",
                )
    except (ValueError, TypeError, KeyError, OSError, np.linalg.LinAlgError) as error:
        parser.error(str(error))
    print(
        json.dumps(
            {
                "status": "numerical estimate",
                "parameters": p,
                "diagnostics": diagnostics,
                "initial_yz": yz[0].tolist(),
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
