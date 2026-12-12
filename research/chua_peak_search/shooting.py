"""Numerical flight matching and rejection of unsuitable seeds."""

import itertools
import math

import numpy as np
import scipy.linalg as la
from scipy.linalg import expm
from scipy.optimize import brentq


class Solve:
    """Unknowns (y,z,duration) for each flight, beta and a normalized multiplier vector.
    The bordered linearized closing equations include flight-time shifts and
    impose the marked multiplier only at the seam.
    """

    def __init__(self, code):
        self.reg, self.s, self.t0, self.inv = code

        self.lam = -0.5 if self.inv == 1 else 0.5
        self.n = len(self.s)
        self.z = np.arange(self.n) * 3
        self.R = self.z[:, None] + np.arange(3)
        self.ss = np.r_[self.s[1:], self.s[0] * self.inv]
        self.nei = np.roll(self.R, -1, axis=0)
        self.mult = np.ones(self.n)
        self.mult[-1] = self.inv
        self.params = (9.0, -8 / 7, -5 / 7)

    def mats(self, b, t):
        a, m0, m1 = self.params
        A = np.array([[[-a * (1 + m), a, 0], [1, -1, 1], [0, -b, 0]] for m in (m0, m1)])
        ii = np.abs(self.reg)
        L, R = np.linalg.eig(A)
        ri = np.linalg.inv(R)
        L = L[ii]
        rr = R[ii]
        q = ri[ii]
        e = np.exp(t[:, None] * L)
        E = np.real((rr * e[:, None, :]) @ q)
        d = L[:, :, None] - L[:, None, :]
        dd = e[:, :, None] - e[:, None, :]
        v = dd / (d + np.eye(3)) + np.eye(3) * (t[:, None] * e)[:, None, :]
        B = np.real(rr @ (-q[:, :, 2, None] * rr[:, None, 1, :] * v) @ q)
        eq = self.reg[:, None] * (m1 - m0) / (1 + m1) * np.array([1.0, 0.0, -1.0])
        return A[ii], E, B, eq

    def basic(self, x, ext=False):
        n = self.n
        r = self.R
        ni = self.nei
        B = 3 * n
        t = x[self.z + 2]
        b = x[-1]
        A, E, Eb, eq = self.mats(b, t)
        X = np.c_[self.s, x[self.z], x[self.z + 1]]
        Y = (E @ (X - eq)[:, :, None])[:, :, 0]
        f = (A @ Y[:, :, None])[:, :, 0]
        Q = (Eb @ (X - eq)[:, :, None])[:, :, 0]
        J = np.zeros((B, B + 1))
        J[r[:, :, None], r[:, None, :]] = np.concatenate(
            [E[:, :, 1:], f[:, :, None]], -1
        )
        J[self.z + 1, ni[:, 0]] -= self.mult
        J[self.z + 2, ni[:, 1]] -= self.mult
        J[:, -1] = Q.ravel()
        F = Y + eq - np.c_[self.ss, x[ni[:, 0]] * self.mult, x[ni[:, 1]] * self.mult]
        if not ext:
            return F.ravel(), J
        L = J[:, :B].copy()
        L[-2, 0] += self.inv * (1 - self.lam)
        L[-1, 1] += self.inv * (1 - self.lam)
        return F.ravel(), J, L, A, E, Eb, Q, Y, f

    def extend(self, x):
        _f, _j, l, *_ = self.basic(x, True)
        vec = la.svd(l)[2][-1]
        return np.r_[x, vec]

    def full(self, x):
        n = self.n
        B = n * 3
        u = x[: B + 1]
        v = x[B + 1 :]
        r = self.R
        f, j, l, A, E, Eb, Q, Y, F = self.basic(u, True)
        g = l @ v
        P = np.zeros_like(j)
        vv = np.c_[np.zeros(n), v[self.z], v[self.z + 1]]
        t = v[self.z + 2]
        W = (E @ vv[:, :, None])[:, :, 0] + F * t[:, None]
        Wd = (A @ W[:, :, None])[:, :, 0]
        P[r[:, :, None], r[:, None, :]] = np.concatenate(
            [(A @ E)[:, :, 1:] * t[:, None, None], Wd[:, :, None]], -1
        )
        C = (A @ Q[:, :, None])[:, :, 0]
        C[:, 2] -= Y[:, 1]
        P[:, -1] = ((Eb @ vv[:, :, None])[:, :, 0] + C * t[:, None]).ravel()
        J = np.zeros((2 * B + 1, 2 * B + 1))
        J[:B, : B + 1] = j
        J[B:-1, : B + 1] = P
        J[B:-1, B + 1 :] = l
        J[-1, B + 1 :] = v
        return np.r_[f, g, (v @ v - 1) / 2], J

    def refine(self, x0, it=35):
        x = self.extend(x0)
        for i in range(it):
            f, j = self.full(x)
            if np.max(abs(f)) < 1e-12:
                break
            dx = la.solve(j, -f)
            t = 1.0
            while t >= 1 / 2048:
                z = x + t * dx
                if (
                    np.max(abs(z[self.z + 2] - self.t0)) < 1.4
                    and abs(z[3 * self.n] - 14.3) < 1.5
                    and np.linalg.norm(self.full(z)[0]) < np.linalg.norm(f)
                ):
                    break
                t /= 2
            if t < 1 / 2048:
                break
            x = z
        return x[: self.n * 3 + 1], np.max(abs(self.full(x)[0])), i


def require(ok, message):
    if not ok:
        raise ValueError(message)


def extrema(A, offset, duration):
    """Interior zeros of e1^T A exp(At) offset for a real root and a complex pair.

    Divide x' by exp(real_root*t). The derivative of the rescaled quantity
    is an exponential times a sinusoid. Its zeros partition the flight into
    monotone pieces, so a bracketing solve finds every simple extremum without
    sampling the waveform on an arbitrary time mesh.
    """
    eig, V = np.linalg.eig(A)
    i = int(np.argmin(abs(eig.imag)))
    j = int(np.argmax(eig.imag))
    omega = eig[j].imag
    require(abs(eig[i].imag) < 1e-12 and omega > 1e-8, "Unexpected spectrum")
    coef = V[0] * eig * np.linalg.solve(V, offset)
    a = coef[i].real
    b, c = 2 * coef[j].real, -2 * coef[j].imag
    d = eig[j].real - eig[i].real
    cos_coef, sin_coef = d * b + omega * c, d * c - omega * b
    require(math.hypot(cos_coef, sin_coef) > 1e-12, "Unresolved oscillation")
    first = math.atan2(-cos_coef, sin_coef) % math.pi
    breaks = [0.0]
    for m in range(2 + math.ceil(omega * duration / math.pi)):
        t = (first + m * math.pi) / omega
        if 0 < t < duration:
            breaks.append(t)
    breaks.append(duration)

    def g(t):
        return a + math.exp(d * t) * (b * math.cos(omega * t) + c * math.sin(omega * t))

    roots = []
    for left, right in itertools.pairwise(breaks):
        gl, gr = g(left), g(right)
        require(min(abs(gl), abs(gr)) > 1e-12, "Endpoint or degenerate extremum")
        if gl * gr < 0:
            t = brentq(g, left, right, xtol=1e-14)
            roots.append((t, 1 if gl > 0 else -1))  # +1 for a maximum of x
    return roots


def flight_checks(D, x):
    t = x[D.z + 2]
    b = x[-1]
    s = D.s
    if not np.isfinite(x).all() or min(t) < 1.0e-7:
        raise ValueError("Nonpositive or unresolved time")
    A, E, _, c = D.mats(b, t)
    X = np.c_[s, x[D.z], x[D.z + 1]]
    if np.max(abs(D.basic(x)[0])) > 1e-8:
        raise ValueError("Bad closure")
    count = 0
    gap = 10.0
    for j, r in enumerate(D.reg):
        U = X[j] - c[j]
        v = (A[j] @ U)[0]
        w = (A[j] @ E[j] @ U)[0]
        if min(v * s[j] * (1 if r else -1), w * D.ss[j] * (-1 if r else 1)) < 1e-7:
            raise ValueError("Bad direction")
        for h, kind in extrema(A[j], U, t[j]):
            a = c[j, 0] + (expm(A[j] * h) @ U)[0]
            gap = min(gap, r * a - 1 if r else 1 - abs(a))
            count += 1
    if gap < 1.0e-8:
        raise ValueError("Grazing or earlier hit")
    hits = X[::2]
    if D.inv == -1:
        hits = np.vstack([hits, -hits])
    if len(hits) > 1 and min(np.max(abs(hits[1:] - hits[0]), axis=1)) < 1e-9:
        raise ValueError("Possible repetition")
    det = D.inv * np.exp(t @ np.trace(A, axis1=-2, axis2=-1))
    if abs(det) >= abs(D.lam):
        raise ValueError("Companion multiplier may be unstable")
    return sum(t) * (2 if D.inv == -1 else 1), count if D.inv == -1 else count // 2
