"""Deform superstable quadratic kneading codes into Chua section returns."""

import numpy as np
from scipy.optimize import root


def wordof(y):
    x = -np.array(y)
    x = np.roll(x, -(x.argmin() - 1))
    return "C" + "".join("L" if i > x[0] else "R" for i in x[1:])


def quad(word):
    if not word.startswith("C") or set(word[1:]) - set("RL") or len(word) < 2:
        raise ValueError("Use C followed by L/R")
    sign = np.array([0] + [1 if t == "L" else -1 for t in word[1:]])
    l = -2.0
    r = 0.0
    for j in range(60):
        c = (l + r) / 2
        x = 0.0
        sg = 1
        for s in [*sign[1:], 0]:
            x = x * x + c
            if np.sign(x) != s or s == 0:
                if np.sign(x) == s:
                    l = r = c
                elif (np.sign(x) - s) * sg > 0:
                    r = c
                else:
                    l = c
                break
            sg *= s
    x = 0.0
    xs = []
    for i in word:
        xs.append(x)
        x = x * x + c
    if abs(x) > 1e-7 or wordof(-np.array(xs)) != word:
        raise ValueError(f"not admissible {word}: {c} {x} {wordof(-np.array(xs))}")
    return c, np.array(xs)


class Chart:
    def __init__(self, seed, alpha=9.0, m0=-8 / 7, m1=-5 / 7):
        self.alpha, self.m0, self.m1 = alpha, m0, m1
        self.ts = seed["q"][2:]

        def cost(r):
            H, D, _t = self.eval(r[:2][None, :], r[2])
            return [*(H[0] - r[:2]), np.trace(D[0])]

        ans = root(cost, [*seed["q"][:2], seed["beta"]], tol=1e-11)
        if np.max(abs(np.array(cost(ans.x)))) >= 1e-7:
            raise ValueError("Failed to center return chart")
        self.origin = ans.x[:2]
        self.b = ans.x[2]
        _H, D, self.tt = self.eval(self.origin[None, :], self.b)
        self.ts = self.tt[0]
        R = (
            self.eval(self.origin + np.array([[2e-5, 0], [-2e-5, 0]]), self.b)[0].mean(
                axis=0
            )
            - self.origin
        )
        self.h = R[1] / R[0]
        self.T = np.array([[1.0, 0.0], [self.h, 1.0]])
        self.Ti = np.linalg.inv(self.T)

        def tr(x, db):
            e = self.eval(
                (self.origin + np.array(x) @ self.T.T).reshape((-1, 2)), self.b + db
            )
            return (e[0][0] - self.origin) @ self.Ti.T

        t = 1e-5
        self.k = (tr([t, 0], 0) + tr([-t, 0], 0))[0] / (2 * t * t)
        db = 1e-6
        self.dp = (tr([0, 0], db) - tr([0, 0], -db)) / (2 * db)
        self.D = self.Ti @ D[0] @ self.T
        self.scale = 1 / (
            self.k * (self.dp[0] + self.dp[1] * self.D[0, 1] / (1 - self.D[1, 1]))
        )
        self.fv = self.dp[1] / (1 - self.D[1, 1])

    def eval(self, Q, beta):
        al = self.alpha
        mats = []
        for m in (self.m0, self.m1):
            A = np.array([[-al * (1 + m), al, 0], [1, -1, 1], [0, -beta, 0]])
            l, V = np.linalg.eig(A)
            W = np.linalg.inv(V)
            mats.append((A, l, V, W))
        c = (self.m1 - self.m0) / (1 + self.m1) * np.array([1.0, 0.0, -1.0])
        state = np.column_stack([np.zeros(len(Q)), Q])
        M = np.broadcast_to(np.eye(3), (len(Q), 3, 3))
        times = []
        for i, s in enumerate(self.ts):
            R = i % 2
            A, l, V, W = mats[R]
            center = R * c
            coeff = (state - center) @ W.T * V[0]
            tar = (1 if i < 4 else 0) - center[0]
            t = np.full(len(Q), s)
            for j in range(12):
                r = coeff * np.exp(t[:, None] * l[None, :])
                dt = (np.real(r.sum(axis=1)) - tar) / np.real(r @ l)
                if np.max(abs(dt)) < 3.0e-15:
                    break
                t -= dt
            if np.max(abs(dt)) > 1.0e-10 or min(t) <= 0:
                raise ValueError("Flight Newton failed")
            E = np.real((V * np.exp(t[:, None, None] * l[None, None, :])) @ W)
            state = center + np.einsum("kij,kj->ki", E, state - center)
            state[:, 0] = int(i < 4)
            times.append(t)
            M = E @ M
        v = state @ mats[0][0].T
        J = M[:, 1:, 1:] - v[:, 1:, None] * M[:, None, 0, 1:] / v[:, 0, None, None]
        return -state[:, 1:], -J, np.array(times).T

    def H(self, X, p):
        db = p * self.scale
        Q = self.origin + (X / self.k) @ self.T.T + np.array([0, self.fv * db])
        Y, D, _t = self.eval(Q, self.b + db)
        return self.k * (
            Y - self.origin - np.array([0, self.fv * db])
        ) @ self.Ti.T, self.Ti @ D @ self.T


def hom(m, X, p, t):
    Y, D = m.H(X, p)
    Y *= t
    D *= t
    Y[:, 0] += (1 - t) * (X[:, 0] ** 2 + p)
    D[:, 0, 0] += 2 * (1 - t) * X[:, 0]
    return Y, D


def residual(m, w, t, target, derivative=True):
    X = w[:-1].reshape(-1, 2)
    p = w[-1]
    n = len(X)
    Y, D = hom(m, X, p, t)
    B = [np.eye(2)]
    for A in D:
        B.append(A @ B[-1])
    k = 1.0 / target if target else 0
    lam = np.trace(B[-1]) - k * np.prod(np.linalg.det(D)) - target
    R = np.r_[(Y - np.roll(X, -1, axis=0)).flatten(), lam]
    if not derivative:
        return R
    W = np.zeros((len(w), len(w)))
    L = np.eye(2)
    G = np.array(
        [[1 - k * B[-1][1, 1], k * B[-1][0, 1]], [k * B[-1][1, 0], 1 - k * B[-1][0, 0]]]
    )
    grad = np.zeros_like(D)
    for i in reversed(range(n)):
        grad[i] = (B[i] @ G @ L).T
        L = L @ D[i]
        W[i * 2 : i * 2 + 2, i * 2 : i * 2 + 2] = D[i]
        j = (i + 1) % n
        W[i * 2 : i * 2 + 2, j * 2 : j * 2 + 2] -= np.eye(2)
    h = 2e-5
    Y1, D1 = hom(m, X, p + h, t)
    Y2, D2 = hom(m, X, p - h, t)
    W[:-1, -1] = ((Y1 - Y2) / (2 * h)).ravel()
    W[-1, -1] = np.sum(grad * (D1 - D2)) / (2 * h)
    for k in range(2):
        E = h * np.eye(2)[k]
        dD = hom(m, X + E, p, t)[1] - hom(m, X - E, p, t)[1]
        W[-1, k:-1:2] = np.sum(grad * dD, axis=(1, 2)) / (2 * h)
    return R, W


def solve(m, w, t, tar):
    for it in range(13):
        r, J = residual(m, w, t, tar)
        e = np.linalg.solve(J, r)
        if not np.all(np.isfinite(e)) or np.max(abs(e)) > 0.8:
            raise ValueError("far")
        if np.max(abs(e)) < 1e-10 and np.max(abs(r[:-1])) < 1e-10 and abs(r[-1]) < 2e-6:
            return w, it
        w = w - e
    raise ValueError(f"Newton {np.max(abs(e))} {np.max(abs(r))}")


def predict(m, word, verbose=False):
    p, x = quad(word)
    target = 0.5 if len(word) % 2 else -0.5
    w = np.r_[np.column_stack([x, np.zeros_like(x)]).ravel(), p]
    step = 0.25
    t = 0.0
    a = w.copy()
    s = 0.0
    while t < 1 - 1.0e-10:
        tn = min(t + step, 1.0)
        try:
            u, it = solve(
                m, w if t == 0 else w + (w - a) * ((tn - t) / (t - s)), tn, target * tn
            )
            if np.max(np.abs(w - u)) > 4 * (tn - t):
                raise ValueError("jump")
        except ValueError:
            step /= 2
            if step < 0.0005:
                raise
            continue
        if verbose:
            print(round(tn, 4), it, u[-1], wordof(-u[:-1:2]))
        s = t
        t = tn
        a = w
        w = u
        step = min(0.28, step * 1.6)
    return w
