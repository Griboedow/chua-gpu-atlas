"""Interval certificate of a change of itinerary within a stable family."""

import json
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(ROOT / "research" / x) for x in ("chua_layer_atlas", "chua_word_prediction")
]
from curvature import certify
from insert import audit_path, check
from peak_event import frechet
from peak_windows import expand

from validate import data, equations, identity, norm, parts

if not __debug__:
    raise RuntimeError("Enable assertions")


def field_at(shift):
    def field(beta, reg):
        h = -b(9) / 7 + shift if reg == 0 else b(18) / 7
        c = reg * (b(3) / 2 - 7 * shift / 18)
        return mat([[-h, 9, 0], [1, -1, 1], [0, -beta, 0]]), mat([[c], [0], [-c]])

    return field


def system(z, word, flight):
    """Append contact constraints to the normalized multiple shooting system."""
    v, shift, h = z[:-2], z[-2], z[-1]
    field = field_at(shift)
    lam = -b(1) / 2
    f, J, D = equations(v, word, lam, 1, field_fn=field)
    n = len(v)
    g, H = mat(n + 2, 1), mat(n + 2, n + 2)
    for i in range(n):
        g[i, 0] = f[i, 0]
        for j in range(n):
            H[i, j] = J[i, j]
    M, dM, dlog = identity(3), mat(3, 3), b(0)
    for i in range(2 * len(word)):
        A, c, U, t = parts(v, word, i, field)
        side = 0 if i % 2 else word[i // 2]
        da = mat(3, 3)
        da[0, 0] = 0 if side else -1
        dc = mat([[-1], [0], [1]]) * (b(7) * side / 18)
        E, dE = frechet(A, da, t)
        col = dc + dE * (U - c) - E * dc
        for j in range(3):
            H[3 * i + j, n] = col[j, 0]
        dM, M = dE * M + E * dM, E * M
        dlog += t * da.trace()
        if i != flight:
            continue
        assert side == 1
        db = mat(3, 3)
        db[2, 1] = -1
        L, dL = frechet(A, db, h)
        W = L * (U - c)
        g[n, 0] = c[0, 0] + W[0, 0] - 1
        g[n + 1, 0] = (A * W)[0, 0]
        for k, r in [
            (3 * i, L * mat([[0], [1], [0]])),
            (3 * i + 1, L * mat([[0], [0], [1]])),
            (n - 1, dL * (U - c)),
            (n, -L * dc),
            (n + 1, A * W),
        ]:
            H[n, k] = r[0, 0] + (dc[0, 0] if k == n else 0)
            H[n + 1, k] = (A * r)[0, 0]
    H[n - 1, n] = dM.trace() - D * dlog / lam
    return g, H, D, J, field


def slope(v, word, field, idx, h, J, D, q):
    """Differentiate the unnormalized closure with fixed h0 and contact time."""
    n = len(v) - 1
    F = mat(n, n, [J[i, j] for i in range(n) for j in range(n)])
    col = mat(n, 1, [-J[i, n] for i in range(n)])
    dv = F.solve(col).entries()
    A, c, U, _ = parts(v, word, idx, field)
    db = mat(3, 3)
    db[2, 1] = -1
    L, dL = frechet(A, db, h)
    W = dL * (U - c) + L * mat([[0], [dv[3 * idx]], [dv[3 * idx + 1]]])
    norm_der = J[n, n] + sum(J[n, i] * dv[i] for i in range(n))
    dD = D * sum(
        parts(v, word, i, field)[0].trace() * dv[3 * i + 2]
        for i in range(len(word) * 2)
    )
    qp = (norm_der + (-2 - q) * dD) / (1 + D)
    return W[0, 0], (A * W)[0, 0], qp


def regular(Z, word, field, idx, gap):
    """Continue the old 46-flight solution to the right of contact."""
    end = b("2e-58")
    param = Z[-3] + b(0).union(end)
    assert 14 < param < b("14.7")
    p = [v.mid() for v in Z[:-3]]
    n = len(p)
    r = b("1e-38")
    V = [v + b(0, r) for v in p]
    assert all(abs(z - p0) < r for z, p0 in zip(Z[:-3], p))
    lam = -b(1) / 2
    f = equations([*p, param], word, lam, 1, field_fn=field)[0]
    f = mat(n, 1, f.entries()[:n])
    v = [*V, param]
    F, J, D = equations(v, word, lam, 1, field_fn=field)
    A = mat(n, n, [J[i, j] for i in range(n) for j in range(n)])
    C = A.mid().inv().mid()
    ratio = norm(C * f) / r + norm(identity(n) - C * A)
    assert ratio < 1
    q = (F[n, 0] + lam - 2 * D) / (1 + D)
    assert 0 < D < 1 and abs(q) < 1
    h = Z[-1]
    dx, du, qp = slope(v, word, field, idx, h, J, D, q)
    assert dx > 250 and abs(du) < 350
    assert 350**2 * end / 2 < 250
    assert qp < -b("2e28")
    offset = -gap / qp
    assert 0 < offset < end
    peaks, returns, cells = audit_path([*v, h], word, field, idx, None)
    return {
        "radius": "1e-38",
        "beta_span": "2e-58",
        "ratio": ratio.str(12),
        "peaks": peaks,
        "returns": returns,
        "cells": cells,
        "q_range": q.str(12),
        "det": D.str(12),
        "derivative": dx.str(12),
        "velocity_derivative": du.str(12),
        "q_derivative": qp.str(12),
        "level_beta_offset": offset.str(18),
    }


def verify():
    file = ROOT / "results/chua-peak-search/peaks.jsonl"
    row = expand(
        next(x for x in map(json.loads, file.read_text().splitlines()) if x["K"] == 36)
    )
    word, s = data(row)
    assert s == 1
    ctx.dps = 165
    flight = 28
    p = [b(v).mid() for X, t in zip(row["states"], row["t"]) for v in [*X[1:], t]]
    p.extend([b(row["beta"]).mid(), b(0), b("3.605").mid()])
    for _ in range(18):
        f, H, *_ = system(p, word, flight)
        if norm(f) < b("1e-100"):
            break
        p = [(x - d).mid() for x, d in zip(p, H.mid().solve(f.mid()).entries())]
    else:
        raise ArithmeticError("Contact iteration failed")
    r = b("1e-96")
    Z = [x + b(0, r) for x in p]
    _, H, D, J, field = system(Z, word, flight)
    C = H.mid().inv().mid()
    ratio = norm(C * f) / r + norm(identity(len(Z)) - C * H)
    assert ratio < 1 and 0 < D < b(1) / 2
    h = Z[-1]
    tau = -b(1) / 2 - 2 * D
    speed, _, qp = slope(Z[:-2], word, field, flight, h, J, D, tau / (1 + D))
    accel = H[len(Z) - 1, len(Z) - 1]
    assert speed > 0 and accel > 0
    h0 = -b(9) / 7 + Z[-2]
    assert b("-1.30") < h0 < b("-1.27")
    assert 14 < Z[-3] < b("14.7")
    peaks, returns, cells = audit_path([*Z[:-2], h], word, field, flight, None)
    period = sum(Z[2:-3:3])
    # Rebase the full variational return to the instant of grazing.
    A, _, _, T = parts(Z[:-2], word, flight, field)
    M = (A * (T - Z[-1])).exp()
    for i in range(1, len(word) * 2):
        B, _, _, dt = parts(Z[:-2], word, (i + flight) % (2 * len(word)), field)
        M = (B * dt).exp() * M
    M = (A * Z[-1]).exp() * M
    assert (M.trace() - 1).overlaps(tau)
    coeff = 2 * (2 * speed / accel).sqrt()
    delta = b(18) / 7 - h0
    q_sqrt = coeff * delta * ((1 + D) * M[0, 0] - tau * D) / (1 + D) ** 2
    assert q_sqrt < 0 and qp < 0
    target = "-0.500000000000000000000000000001"
    gap = tau / (1 + D) - b(target)
    right = regular(Z, word, field, flight, gap)
    inserted, (V, U, G, fu) = check(Z, word, field, flight, b(target))
    turning = certify(
        V, word, field, flight, U, G, fu, -q_sqrt / coeff, gap, -accel / (4 * speed)
    )
    return {
        "beta": Z[-3].str(82),
        "shift": Z[-2].str(82),
        "h": Z[-1].str(82),
        "h0": h0.str(82),
        "period": period.str(36),
        "peaks": peaks,
        "returns": returns,
        "radius": "1e-96",
        "ratio": ratio.str(12),
        "det": D.str(24),
        "duration_coefficient": coeff.str(30),
        "q_coefficient": q_sqrt.str(30),
        "Mxx": M[0, 0].str(30),
        "q_right_derivative": qp.str(30),
        "curvature": accel.str(30),
        "derivative": speed.str(30),
        "flight_count": len(word) * 2,
        "flight_index": flight,
        "word": word,
        "cells": cells,
        "right": right,
        "inserted": inserted,
        "target_q": target,
        "turning": turning,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
