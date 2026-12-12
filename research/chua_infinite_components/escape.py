"""A linking invariant from the right outer stable separatrix of Chua's circuit."""

from itertools import pairwise, product

from flint import arb as b

if not __debug__:
    raise RuntimeError("Enable assertions for the interval proofs")


def ball(left, right):
    return b(str(left)).union(b(str(right)))


def root(a, beta, h, sign):
    def poly(t):
        return (t + h) * (t * t + t + beta) - a * t

    r = ball("2.16", "2.27") if sign == 1 else ball("-4", "-3.9")
    assert poly(r.lower()) < 0 and poly(r.upper()) > 0
    for _ in range(5):
        d = (r * r + r + beta) + (r + h) * (2 * r + 1) - a
        r = r.intersection(r.mid() - poly(r.mid()) / d)
    d = (r * r + r + beta) + (r + h) * (2 * r + 1) - a
    ell = [(r * r + r + beta) / d, a * r / d, a / d]
    return sign * r, ell


def axes(a, beta, h, k):
    R, ell = root(a, beta, k, -1)
    rho = (k - h) * ell[0] / R
    assert rho > 0
    q = -h / k
    v = [b(1), (k - R) / a, (k - R) * beta / (a * R)]
    E = [1 + q, b(0), -(1 + q)]
    seed = [e - q * t for e, t in zip(E, v)]
    tip = [e + t for e, t in zip(E, v)]
    return R, ell, rho, seed, tip


def prop(a, beta, h, k):
    R, _ell, rho, _seed, tip = axes(a, beta, h, k)
    q = -h / k
    r, mid = root(a, beta, h, 1)
    c = (r + 1 + h) / 2
    w = (-h * beta / r - c * c).sqrt()

    def amplitudes(U, dx):
        D = 1 - U
        G = (dx + r * U - c * D) / w
        u = rho * R * U / (R + r)
        m = rho * R / ((R - c) ** 2 + w * w)
        d = m * ((R - c) * D + w * G)
        g = m * ((R - c) * G - w * D)
        return (U, D, G), (u, d, g)

    C, UC = amplitudes(
        (q * R * (k - h - R + 2 * c) - h * beta / r)
        / (r * r + 2 * r * c - h * beta / r),
        -R * q,
    )
    K, UK = amplitudes(mid[0], h)

    def basis(t):
        cos = (t * w).cos()
        sin = (t * w).sin()
        f = (c * t).exp()
        return ((-r * t).exp(), f * cos, f * sin)

    def at(coeff, v):
        return sum(x * y for x, y in zip(coeff, v))

    def derivative(coeff, v):
        U, D, G = coeff
        return at((-r * U, c * D + w * G, c * G - w * D), v)

    def enclosure(coeff, T):
        t = T.mid()
        v = basis(t)
        return at(coeff, v) + derivative(coeff, basis(T)) * (T - t)

    def normal(coeff):
        U, D, G = coeff
        Y = b(143) / 200
        Z = b(53) / 100
        k0 = 1 - Z + (Y + Z) * h / a
        k1 = -(Y + Z + Z * h) / a
        k2 = Z / a
        v = k0 + k1 * c + k2 * (c * c - w * w)
        j = w * (k1 + 2 * c * k2)
        return U * (k0 - k1 * r + k2 * r * r), v * D + j * G, v * G - j * D

    tipmargin = tip[0] + b(143) * tip[1] / 200 + b(53) * tip[2] / 100
    return (
        C,
        UC,
        K,
        UK,
        enclosure,
        rho,
        basis,
        at,
        derivative,
        normal(C),
        normal(K),
        tipmargin,
    )


def check(a, beta, h, k, n=80):
    C, UC, K, UK, enc, rho, basis, at, derivative, NC, NK, nmargin = prop(a, beta, h, k)
    step = b(1) / n
    assert n % 20 == 0
    start = 3 * n // 4
    m = 8 * n // 5
    for i in range(start):
        T = step * b(i).union(b(i + 1))
        z = enc(C, T)
        nmargin = nmargin.min(enc(NC, T).lower())
        if not (z > -1 and (z < 1 or derivative(C, basis(T)) < 0)):
            return False, ("start", i, z)
    ku = b(0)
    kernels = []
    nk = []
    for i in range(m - start):
        T = step * b(i).union(b(i + 1))
        x = enc(K, T)
        if not x > 0:
            return False, ("K", i, x)
        nk.append(enc(NK, T).upper().max(b(0)))
        kernels.append(x.abs_upper())
        ku = ku.max(enc(UK, T).abs_upper())
    normweights = [(k - h) * a.max(d) * step for a, d in pairwise(nk)]
    kernel = [(k - h) * a.max(d) * step for a, d in pairwise(kernels)]
    p = kernels[0] * (k - h)
    assert p * step < 1
    mass = b(0)
    extras = []
    for i in range(start, m):
        T = step * b(i).union(b(i + 1))
        z = enc(C, T)
        if not z < 1:
            return False, ("late", i, z)
        correction = sum(v * k for v, k in zip(reversed(extras), kernel))
        extra = (-1 - z.lower() + correction).max(b(0)) / (1 - p * step)
        nloss = sum(
            v * k for v, k in zip(reversed(extras), normweights)
        ) + extra * step * nk[0] * (k - h)
        nmargin = nmargin.min((enc(NC, T) - nloss).lower())
        extras.append(extra.upper())
        mass = (mass + extra * step).upper()
        if not z.lower() - correction > -1:
            assert enc(UC, T) - ku * (k - h) * mass + rho > b(".1"), (
                i,
                enc(UC, T) - ku * (k - h) * mass + rho,
            )
    final = at(UC, basis(b(8) / 5))
    margin = final - rho - ku * (k - h) * mass
    return margin > 0 and nmargin > 0, (margin.lower(), nmargin, mass)


def boxes(N):
    assert len(N) == 4 and min(N) > 0

    def split(lo, hi, n):
        l = b(str(lo))
        step = (b(str(hi)) - l) / n
        for i in range(n):
            yield (l + i * step).union(l + (i + 1) * step)

    return product(
        *(
            split(lo, hi, n)
            for (lo, hi), n in zip(
                [("9", "9.015"), ("14", "14.7"), ("-1.30", "-1.27"), ("2.57", "2.58")],
                N,
            )
        )
    )
