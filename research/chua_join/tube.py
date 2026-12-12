"""Taylor enclosures of the closed affine flights and their Jacobian."""

from flight_bounds import modes as fbmodes
from flint import arb as b
from flint import arb_mat as mat
from quadratic import I, J, z


def roots(a, h, k, beta, outer):
    """Enclose the two relevant eigenvalues and left eigenvectors.

    After two Newton steps use the exact cubic residual remainder.
    A perturbation to beta changes each simple root by its implicit
    derivative evaluated over the whole interval times the increment.
    """
    H = k if outer else h
    c = 1 - h / k if outer else J(0)
    A, B, K = [(q.x + q.d).real for q in (a, beta, H)]
    R, s, w = fbmodes(A, K / A - 1, B, outer)

    def fun(r):
        return (r + H) * (r * r + r + beta) - a * r

    def der(r):
        return (r * r + r + beta) + (r + H) * (2 * r + 1) - a

    t = J(
        fbmodes(a.p[0].real, H.p[0].real / a.p[0].real - 1, beta.p[0].real, outer)[
            0
        ].mid()
    )
    first = t - fun(t) / der(t)
    d = der(first)
    r = first - fun(first) / d
    Y = R.union(first.x.real)
    re = (
        -((fun(first).x / ((Y * Y + Y + B) + (Y + K) * (2 * Y + 1) - A)) ** 2)
        * (R + 2 * first.x + 1 + H.x)
        / d.x
    )
    r.r += re
    r.x += re
    sigma = -(1 + H + r) / b(2)
    omega = (-H * beta / r - sigma * sigma).sqrt()
    result = []
    for t, p in [(r, z(R)), (sigma + omega * z(0, 1), z(s, w))]:
        t.d = -beta.d * (p + K) / (p * p + p + B + (p + K) * (2 * p + 1) - A)
        l = t + H
        rb = -l / der(t)
        result.append((t, l, l / t, rb, -H * rb / (t * t)))
    return c, result


def linear(P, X, word, pivot):
    """Signed half return. Coefficients and remainder of F, and of J over the tube."""
    a, h, k, T = P
    n = len(X) - 1
    F = [None] * (n + 1)
    G = [[None] * (n + 1) for i in range(n + 1)]
    roots0 = [roots(a, h, k, X[-1], outer) for outer in (False, True)]
    for i in range(n // 3):
        l = 3 * i
        j = (l + 3) % n
        c, pair = roots0[(i + 1) % 2]
        c = c * word[i // 2]
        t = X[l + 2]
        for ix, (r0, L, q, db, dq) in enumerate(pair):
            # Match in the contracting time direction for each mode.
            e = 1 if (r0.x + r0.d).real < 0 else -1
            assert e * (r0.x + r0.d).real < 0
            u, v = (l, j) if e == 1 else (j, l)
            su = -1 if u == 0 and j == 0 else 1
            sv = -1 if v == 0 and j == 0 else 1
            xx = su * (word[u // 6] + L * X[u] + q * X[u + 1]) + c * (q - 1)
            yy = sv * (word[v // 6] + L * X[v] + q * X[v + 1]) + c * (q - 1)
            E = (e * r0 * t).exp()
            z = E * xx - yy
            dx = su * (db * X[u] + dq * X[u + 1]) + c * dq
            dy = sv * (db * X[v] + dq * X[v + 1]) + c * dq
            row = {
                u: su * E * L,
                u + 1: su * E * q,
                v: -sv * L,
                v + 1: -sv * q,
                l + 2: e * E * r0 * xx,
                n: E * (dx + e * db * t * xx) - dy,
            }
            for ofs, key in enumerate(["real", "imag"] if ix else ["real"]):
                pos = l + ix + ofs
                F[pos] = [getattr(c, key) for c in z.p] + [getattr(z.r, key)]
                for col, val in row.items():
                    G[pos][col] = [getattr(c, key) for c in val.p] + [
                        getattr(val.r + val.d, key)
                    ]
    z = X[pivot] - T
    F[n] = [c.real for c in z.p] + [z.r.real]
    G[n][pivot] = [b(1)] + [b(0)] * 15
    f = mat(F)
    A = [
        mat(n + 1, n + 1, [u[k] if u is not None else 0 for row in G for u in row])
        for k in range(16)
    ]
    return f, A


def bound(B):
    p = B[0] + B[-1]
    for y in B[1:-1]:
        p += y * I
    return p


def verify(P, X, word):
    """First exits using the oscillatory mode from both ends of a flight."""
    a, h, k, _T = P
    beta = X[-1]
    offset = 1 - h / k
    n = 2 * len(word)
    pts = [(word[i // 2], X[3 * i], X[3 * i + 1]) for i in range(n)]
    pts.append(tuple(-v for v in pts[0]))
    cnt = 0
    for i in range(n):
        side = word[i // 2] if i % 2 == 0 else 0
        cnt += first_exit(a, h, k, beta, offset, X[3 * i + 2], pts[i], pts[i + 1], side)
    return cnt


def first_exit(a, h, k, beta, offset, t, start, end, side):
    """Intersect the two voltage and velocity enclosures on each time cell."""
    H = k if side else h
    r, s, w = fbmodes(a, H / a - 1, beta, side)
    c = offset * side
    cnt = 0
    assert t > 0
    x0, y0, _z0 = start
    x1, y1, _z1 = end
    v0 = a * y0 - h * x0
    v1 = a * y1 - h * x1
    assert (1 if side else -1) * x0 * v0 > 0
    assert (-1 if side else 1) * x1 * v1 > 0
    x, y, z = start if side else end
    q = s * s + w * w
    # Extract the real mode at the end where its exponential is largest.
    L = (a * (r * y + z + x) - (1 + r) * h * x + q * (x - c)) / ((r - s) ** 2 + w * w)
    L0 = L if side else L * (-r * t).exp()
    L1 = L * (r * t).exp() if side else L

    def coeff(x, v, L):
        d = x - c - L
        u = v - r * L
        f = (u - s * d) / w
        return d, f, u, s * f - w * d

    coef = [coeff(x, v, L) for x, v, L in [(x0, v0, L0), (x1, v1, L1)]]

    def val(x, j):
        g = x - j
        sn, cs = (w * t * g).sin_cos()
        e = L * (r * t * (x if side else x - 1)).exp()
        d, f, u, v = coef[j]
        E = (s * t * g).exp()
        return c + e + E * (d * cs + f * sn), r * e + E * (u * cs + v * sn)

    stack = [(b(0), b(1), 0)]
    while stack:
        l, u, d = stack.pop()
        z = l.union(u)
        y = (l + u) / 2
        p0, _q0 = val(y, 0)
        p1, _q1 = val(y, 1)
        p = p0.intersection(p1)
        g = val(z, 0)[1].intersection(val(z, 1)[1])
        # Midpoint voltage plus a mean-value remainder at normalized time.
        bnd = p + g * t * (z - y)
        cnt += 1
        if (side and side * bnd > 1) or (not side and abs(bnd) < 1):
            continue
        if l == 0 and g * v0 > 0 and (side or x0 * bnd > -1):
            continue
        if u == 1 and g * v1 > 0 and (side or x1 * bnd > -1):
            continue
        if d == 10:
            raise ArithmeticError("first exit", side, float(y), str(p)[:35])
        stack.extend([(l, y, d + 1), (y, u, d + 1)])
    return cnt
