"""Regular continuation using the duration of a new central visit."""

from enclose import propagate
from flint import arb as b
from flint import arb_mat as mat

from validate import certify_path, identity, norm, parts


def block(A, dA):
    """Exponential and its Fréchet derivative in direction dA."""
    n = A.nrows()
    M = mat(2 * n, 2 * n)
    for i in range(n):
        for j in range(n):
            M[i, j] = M[i + n, j + n] = A[i, j]
            M[i, j + n] = dA[i, j]
    Z = M.exp()
    return tuple(
        mat(n, n, [Z[i, j + q] for i in range(n) for j in range(n)]) for q in (0, n)
    )


def lifted(A, c):
    B = mat(4, 4)
    for i in range(3):
        for j in range(3):
            B[i, j] = A[i, j]
        B[i, 3] = -(A * c)[i, 0]
    return B


def cap(B):
    return mat(3, 3, [B[i, j] for i in range(3) for j in range(3)])


def divided(A, dA, u):
    """(exp(uA)-I)/u and its beta and duration derivatives, also at u=0."""
    M, N, S = mat(8, 8), mat(8, 8), mat(8, 8)
    for i in range(4):
        for j in range(4):
            M[i, j] = u * A[i, j]
            M[i, j + 4] = A[i, j]
            N[i, j] = u * dA[i, j]
            N[i, j + 4] = dA[i, j]
            S[i, j] = A[i, j]
    E, Eb = block(M, N)
    Eu = block(M, S)[1]
    return tuple(
        mat(4, 4, [V[i, j + 4] for i in range(4) for j in range(4)])
        for V in (E, Eb, Eu)
    )


def product(m):
    """Balanced product with the first flight on the right."""
    if len(m) == 1:
        return m[0]
    k = len(m) // 2
    return product(m[k:]) * product(m[:k])


def system(X, word, field, idx, u):
    """Matching and entry constraints, Jacobians, q and determinant."""
    p, h = X[:-1], X[-1]
    n = len(p) - 1
    f, J, fu = mat(n + 2, 1), mat(n + 2, n + 2), mat(n + 2, 1)
    db = mat(4, 4)
    db[2, 1] = -1
    e1 = mat([[0], [1], [0], [0]])
    e2 = mat([[0], [0], [1], [0]])
    matrices = []
    logdet = b(0)
    for i in range(2 * len(word)):
        k = 3 * i
        A, c, U, T = parts(p, word, i, field)
        q = (i + 1) % (2 * len(word))
        target = parts(p, word, q, field)[2]
        C = lifted(A, c)
        V = mat(4, 1, [*U.entries(), 1])
        logdet += A.trace() * T
        if i != idx:
            P, Pb = block(C * T, db * T)
            end = P * V
            cols = {k: P * e1, k + 1: P * e2, k + 2: C * end, n: Pb * V}
            matrices.append(cap(P))
        else:
            B = lifted(*field(p[-1], 0))
            L, Lb = block(C * (h - u / 2), db * (h - u / 2))
            M, Mb = block(B * u, db * u)
            R, Rb = block(C * (T - h - u / 2), db * (T - h - u / 2))
            P, Pb, Pu = divided(B, db, u)
            x = L * V
            y = M * x
            end = R * y
            logdet += u * (B.trace() - C.trace())
            matrices.extend([cap(L), cap(M), cap(R)])
            dx = {k: L * e1, k + 1: L * e2, n: Lb * V, n + 1: C * x}
            f[n, 0] = x[0, 0] - 1
            f[n + 1, 0] = (P * x)[0, 0]
            cols = {}
            for m, D in dx.items():
                J[n, m] = D[0, 0]
                J[n + 1, m] = (P * D)[0, 0] + ((Pb * x)[0, 0] if m == n else 0)
                cols[m] = R * (M * D)
            cols[n] += Rb * y + R * Mb * x
            cols[n + 1] -= C * end
            cols[k + 2] = C * end
            A0 = -(C * x) / 2
            A1 = B * y + M * A0
            A2 = R * A1 - (C * end) / 2
            for j in range(3):
                fu[k + j, 0] = A2[j, 0]
            fu[n, 0] = A0[0, 0]
            fu[n + 1, 0] = (Pu * x + P * A0)[0, 0]
        for j in range(3):
            f[k + j, 0] = end[j, 0] - target[j, 0]
            for m, col in cols.items():
                J[k + j, m] = col[j, 0]
            if j:
                J[k + j, 3 * q + j - 1] = -1
    D = logdet.exp()
    return f, J, fu, (product(matrices).trace() - 1) / (1 + D), D


def audit_path(X, word, field, idx, u):
    """Check crossings, turns and primitivity. None denotes the old itinerary.

    For the old itinerary the caller proves the lower bound x>=1 in the
    convex collar using the beta derivative at the contact time.
    """
    p, h = X[:-1], X[-1]
    turns = zeros = cells = 0
    hits = []
    for i in range(2 * len(word)):
        A, c, U, T = parts(p, word, i, field)
        _, _, V, _ = parts(p, word, (i + 1) % (2 * len(word)), field)
        entry = word[i // 2]
        stop = word[((i + 1) // 2) % len(word)]
        reg = entry if i % 2 == 0 else 0
        assert T > 0
        assert (1 if reg else -1) * entry * (A * (U - c))[0, 0] > 0
        assert (-1 if reg else 1) * stop * (A * (V - c))[0, 0] > 0
        if reg:
            hits.append((entry, U[1, 0], U[2, 0]))
        if i != idx:
            m, k, z = certify_path(A, c, U - c, T, reg, entry, stop)
        elif u is None:
            assert reg == 1
            r = b(1) / 1024
            assert h > r and T - h > r
            collar = propagate(A, U - c, h + b(0, r))
            assert (A * (A * collar))[0, 0] > 1
            past = propagate(A, U - c, h + r)
            first = propagate(A, U - c, h - r)
            assert (A * first)[0, 0] < 0 and (A * past)[0, 0] > 0
            assert c[0, 0] + first[0, 0] > 1 and c[0, 0] + past[0, 0] > 1
            m1, k1, _ = certify_path(A, c, U - c, h - r, 1, 1, 1)
            m2, k2, _ = certify_path(A, c, past, T - h - r, 1, 1, 1)
            m, k, z = m1 + m2 + 1, k1 + k2 + 1, []
        else:
            assert reg == 1
            r = b(1) / 1024
            left = h - u / 2
            right = T - h - u / 2
            assert left > r and right > r
            B, d = field(p[-1], 0)
            x = c + propagate(A, U - c, left)
            y = d + propagate(B, x - d, u)
            center = propagate(B, x - d, b(0).union(u))
            assert center[0, 0] + d[0, 0] > 0 and (B * (B * center))[0, 0] > 0
            before = propagate(A, U - c, left - r.union(0))
            after = propagate(A, y - c, r.union(0))
            assert (A * (A * before))[0, 0] > 0 and (A * (A * after))[0, 0] > 0
            hits.append((1, y[1, 0], y[2, 0]))
            past = propagate(A, y - c, r)
            first = propagate(A, U - c, left - r)
            assert c[0, 0] + first[0, 0] > 1 and c[0, 0] + past[0, 0] > 1
            m1, k1, _ = certify_path(A, c, U - c, left - r, 1, 1, 1)
            m2, k2, _ = certify_path(A, c, past, right - r, 1, 1, 1)
            m, k, z = m1 + m2 + 3, k1 + k2 + 1, []
        cells += m
        turns += k
        zeros += len(z)
    hits += [(-r, -y, -z) for r, y, z in hits]
    for i, (r, y, z) in enumerate(hits):
        for q, j, w in hits[i + 1 :]:
            assert r != q or not y.overlaps(j) or not z.overlaps(w)
    assert turns == 72 and zeros == 18
    return turns // 2, zeros // 2, cells


def check(Z, word, field, idx, target):
    # The seed box Z is for the augmented contact at u=0, including h0 shift.
    X = [*Z[:-2], Z[-1]]
    h = b("6e-28")
    U = b(0).union(h)
    p = [z.mid() for z in X]
    F0, J0, *_ = system(p, word, field, idx, b(0))
    C = J0.mid().inv().mid()
    r = b("1e-36")
    V = [z + b(0, r) for z in p]
    _, J, fu, q, d = system(V, word, field, idx, U)
    Fu = system(p, word, field, idx, U)[2]
    rho = norm(identity(len(Z) - 1) - C * J)
    eta = norm(C * F0) / r + norm(C * Fu) * h / r + rho
    assert eta < 1 and 0 < d < 1 and abs(q) < 1
    assert all(abs(z - p0) < r for z, p0 in zip(X, p))
    peaks, returns, cells = audit_path(V, word, field, idx, U)
    assert 14 < V[-2] < b("14.7")
    vals = []
    samples = []
    for duration in ("0", "1.5e-28", "6e-28"):
        t = b(duration)
        R = mat(len(p), 1, p)
        # Uniform contraction bounds the error at the refined center.
        for _ in range(6):
            f = system(R.entries(), word, field, idx, t)[0]
            R = (R - C * f).mid()
        f = system(R.entries(), word, field, idx, t)[0]
        err = norm(C * f) / (1 - rho)
        W = [x + b(0, err) for x in R.entries()]
        assert all(abs(z - p0) < r for z, p0 in zip(W, p))
        q_exact = system(W, word, field, idx, t)[3]
        vals.append((W[-2], q_exact))
        samples.append(
            {
                "u": duration,
                "error_bound": err.upper().str(12),
                "beta_offset": (W[-2] - Z[-3]).str(24) if duration != "0" else "0",
                "q_plus_half": (q_exact + b(1) / 2).str(24),
            }
        )
    assert vals[0][1] > target > vals[1][1] and vals[2][1] > vals[0][1]
    assert vals[0][0] > vals[1][0] > vals[2][0]
    return {
        "radius": "1e-36",
        "ratio": eta.str(12),
        "contraction": rho.str(12),
        "peaks": peaks,
        "returns": returns,
        "cells": cells,
        "q_range": q.str(12),
        "det": d.str(12),
        "samples": samples,
    }, (V, U, J, fu)
