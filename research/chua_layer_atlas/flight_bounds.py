"""First exits and extrema on already closed affine flights of Chua's circuit."""

from flint import arb as b


def modes(alpha, m, beta, outer):
    """Enclose the spectrum r, sigma +/- i omega in the classical atlas box."""
    k = alpha * (1 + m)

    def characteristic(t):
        return (t + k) * (t * t + t + beta) - alpha * t

    lo, hi = (-4.5, -3.5) if outer else (1.75, 2.75)
    assert characteristic(b(lo)) < 0 < characteristic(b(hi))
    r = b(lo).union(b(hi))
    for _ in range(6):
        d = 3 * r * r + 2 * (1 + k) * r + (beta + k - alpha)
        assert d > 0
        mid = r.mid()
        r = r.intersection(mid - characteristic(mid) / d)
    sigma = -(1 + k + r) / 2
    w2 = -k * beta / r - sigma * sigma
    assert w2 > 0
    return r, sigma, w2.sqrt()


def count_flight(alpha, m0, c, mode, u, v, t, side, count_returns):
    """u,v are actual endpoint boxes, including any seam inversion in v."""
    r, sigma, w = mode
    x0, y0, _ = u
    x1, y1, _ = v
    v0 = alpha * (y0 - (1 + m0) * x0)
    v1 = alpha * (y1 - (1 + m0) * x1)
    assert t > 0
    assert (1 if side else -1) * x0 * v0 > 0
    assert (-1 if side else 1) * x1 * v1 > 0

    # x-c = L exp(r(t-t_ref)) + exp(sigma*t)(D cos(wt) + S sin(wt)).
    # Apply (d/dt-sigma)^2+w^2 at the endpoint with the larger real mode.
    # This avoids amplification of interval uncertainty in the central region.
    x, y, z = u if side else v
    q = sigma * sigma + w * w
    den = (r - sigma) ** 2 + w * w
    L = (alpha * (r * y + z + (1 - (1 + r) * (1 + m0)) * x) + q * (x - c)) / den
    L0 = L if side else L * (-r * t).exp()
    D = x0 - c - L0
    S = (v0 - r * L0 - sigma * D) / w
    # In normalized time h in [0,1], G = exp(-sigma*h*t) dx/dt.
    P = v0 - r * L0
    Q = sigma * S - w * D
    a = w * t
    g = (r - sigma) * t
    b0 = b(0) if side else -r * t
    R = r * L

    def grad(h):
        sn, cs = (a * h).sin_cos()
        e = R * (g * h + b0).exp()
        return e + P * cs + Q * sn, g * e + a * (Q * cs - P * sn)

    def value(h):
        sn, cs = (a * h).sin_cos()
        return (
            c
            + L * (r * t * (h if side else h - 1)).exp()
            + (sigma * t * h).exp() * (D * cs + S * sn)
        )

    # All endpoints of cells have a definite sign of G. A cell either
    # excludes zero or isolates a simple turn by strict monotonicity of G.
    stack = [(b(0), b(1), v0, v1, 0)]
    roots = []
    cells = 0
    while stack:
        l, h, dl, dh, depth = stack.pop()
        cells += 1
        box = l.union(h)
        vel, slope = grad(box)
        if not vel.contains(0):
            assert dl * dh > 0
            continue
        if not slope.contains(0):
            if dl * dh < 0:
                for _ in range(3):
                    mid = box.mid()
                    box = box.intersection(mid - grad(mid)[0] / slope)
                    slope = grad(box)[1]
                    assert not slope.contains(0)
                roots.append(box)
            else:
                assert dl * dh > 0
            continue
        assert depth < 16, ("unresolved turn", l, h)
        for k in (4, 3, 5, 2, 6):
            mid = l + (h - l) * k / 8
            dm = grad(mid)[0]
            if not dm.contains(0):
                break
        else:
            raise ArithmeticError("no transverse cut")
        stack.extend(((mid, h, dm, dh, depth + 1), (l, mid, dl, dm, depth + 1)))

    # Between successive turns x is strictly monotone. Boundary contacts
    # away from the endpoints are impossible if all extrema are interior.
    prev = x0
    changes = 0
    for root in roots:
        mid = root.mid()
        # The centered mean-value form suppresses cancellation between
        # the two oscillatory terms at a turn.
        x = value(mid) + (root - mid) * t * (sigma * t * root).exp() * grad(root)[0]
        if side:
            assert side * x > 1, ("outer", x)
        else:
            assert -1 < x < 1, ("central", x)
            if count_returns:
                assert not x.contains(0), ("critical return", x)
                changes += int((x > 0) != (prev > 0))
                prev = x
    if not side and count_returns:
        changes += int((x1 > 0) != (prev > 0))
    return len(roots), changes, cells


def verify_flights(y, beta, word, s, direction, *, details=False, count_returns=True):
    """Same input as fold.verify_flights. Assumes closure, verifies first exits."""
    if not __debug__:
        raise RuntimeError("Enable assertions")
    n = 2 * len(word)
    assert n > 0 and len(y) == 3 * n + 1 and s in (-1, 1)
    assert all(v in (-1, 1) for v in word)
    da, dm, dn = (b(u) for u in direction)
    a = y[-1]
    alpha, m0, m1 = 9 + a * da, -b(8) / 7 + a * dm, -b(5) / 7 + a * dn
    assert 1 + m1 > 0
    offset = (m1 - m0) / (1 + m1)
    mode = [modes(alpha, m0, beta, False), modes(alpha, m1, beta, True)]
    pts = [(word[i // 2], y[3 * i], y[3 * i + 1]) for i in range(n)]
    pts.append(tuple(s * w for w in pts[0]))
    hits = pts[:-1:2]
    hits += [(-x, -u, -v) for x, u, v in hits]
    for i, (x, u, v) in enumerate(hits):
        for j, z, q in hits[i + 1 :]:
            assert x != j or not u.overlaps(z) or not v.overlaps(q), "primitive"
    counts = []
    for i in range(n):
        side = word[i // 2] if i % 2 == 0 else 0
        try:
            counts.append(
                count_flight(
                    alpha,
                    m0,
                    side * offset,
                    mode[abs(side)],
                    pts[i],
                    pts[i + 1],
                    y[3 * i + 2],
                    side,
                    count_returns,
                )
            )
        except (ArithmeticError, AssertionError) as err:
            raise ArithmeticError(f"flight {i}: {err}") from err
    factor = 2 if s == -1 else 1
    turns, changes, cells = map(sum, zip(*counts))
    assert factor * turns % 2 == 0 and factor * changes % 2 == 0
    k = factor * turns // 2
    if details:
        return {
            "peaks": k,
            "returns": factor * changes // 2 if count_returns else None,
            "cells": cells,
            "turns": [c[0] for c in counts],
        }
    return k
