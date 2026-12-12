"""Interval checks for the exact normalization and the separate forecast beta."""

import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from enclose import certify, certify_path, identity, norm
from polish import equations, parts


def shifted(direction=(0, 0, 0), radius="0", *, center_in_refine=False):
    """Offsets from the rational base. Radius in each of alpha, m0 and m1."""
    da, dm, dn = (b(str(v)) for v in direction)
    a0, m, n = b(9) + da, b(-8) / 7 + dm, b(-5) / 7 + dn
    uncertainty = b(0, str(radius))

    def field(beta, r):
        delta = 0 if center_in_refine and beta.is_exact() else uncertainty
        a, m0, m1 = a0 + delta, m + delta, n + delta
        c = r * (m1 - m0) / (1 + m1)
        return (
            mat([[-a * (1 + (m1 if r else m0)), a, 0], [1, -1, 1], [0, -beta, 0]]),
            mat([[c], [0], [-c]]),
        )

    return field


def data(row):
    inv = row["inv"]
    word = row["regions"][::2]
    assert inv in (-1, 1) and len(word) > 0 and all(abs(v) == 1 for v in word)
    assert row["regions"][1::2] == [0] * len(word)
    assert len(row["states"]) == len(row["t"]) == len(row["regions"])
    assert all(v[0] == word[i // 2] for i, v in enumerate(row["states"]))
    return word, inv


def patch(
    row, direction=(0, 0, 0), qr="1e-36", radius="1e-50", witness=None, precision=115
):
    """Certify a four-dimensional box at the printed beta. No multiplier imposed."""
    ctx.dps = max(precision, 115, len(row["t"]) + 75)
    word, inv = data(row)
    result = certify(
        {"code": word, "symmetric": inv == -1},
        {
            "beta": row["beta"],
            "starts_yz": [u[1:] for u in row["states"]],
            "times": row["t"],
        },
        qr=qr,
        br=radius,
        field_fn=shifted(direction, radius, center_in_refine=True),
        witness=witness,
    )
    result.update(offsets=list(direction), parameter_radius=radius)
    return result


def normalized(
    row, direction=(0, 0, 0), *, radius="1e-64", qr="1e-42", lam=None, witness=None
):
    """Certify the exact real multiplier constraint, solving for beta."""
    word, s = data(row)
    ctx.dps = max(125, 90 + len(row["t"]))
    lam = b(str(row.get("mark", -s * 0.5) if lam is None else lam))
    assert 0 < abs(lam) <= 1
    point = shifted(direction)
    box = shifted(direction, radius)
    p = [b(str(v)).mid() for X, t in zip(row["states"], row["t"]) for v in [*X[1:], t]]
    p.append(b(str(row["beta"])).mid())
    initial = p[:]
    for _ in range(10):
        F, J, _ = equations(p, word, lam, s, field_fn=point)
        if norm(F) < b("1e-82"):
            break
        delta = J.mid().solve(F.mid())
        p = [(v - delta[i, 0]).mid() for i, v in enumerate(p)]
    err = max(abs(u - v).abs_upper() for u, v in zip(initial, p))
    assert err < b("1e-4"), "large marker change"
    # Common preconditioner over all parameters. The ideal ball of radius
    # qr is contained in the rounded boxes used for the interval Jacobian.
    X = [v + b(0, qr) for v in p]
    F, _, _ = equations(p, word, lam, s, field_fn=box)
    _, J, D = equations(X, word, lam, s, field_fn=box)
    C = J.mid().inv().mid()
    ratio = norm(C * F) / b(qr) + norm(identity(len(p)) - C * J)
    assert ratio < 1, ("normalization", str(ratio))
    assert 0 < D < abs(lam)
    n = 2 * len(word)
    factor = 2 if s == -1 else 1
    hits = []
    arcs = []
    turns = returns = 0
    integral = mat(3, 1)
    for i in range(n):
        A, c, U, t = parts(X, word, i, box)
        _, _, V, _ = parts(X, word, (i + 1) % n, box)
        flip = s if i + 1 == n else 1
        V = V * flip
        r = word[i // 2] if i % 2 == 0 else 0
        start = word[i // 2]
        stop = word[((i + 1) % n) // 2] * flip
        assert t > 0
        assert (1 if r else -1) * start * (A * (U - c))[0, 0] > 0
        assert (-1 if r else 1) * stop * (A * (V - c))[0, 0] > 0
        _, k, z = certify_path(A, c, U - c, t, r, start, stop)
        turns += k
        returns += len(z)
        integral += c * t + A.solve(V - U)
        if r:
            hits.append((r, U[1, 0], U[2, 0]))
        arcs.append((A, c, (U[1, 0], U[2, 0]), start, stop, t, r, flip))
    hits += [(-r, -u, -v) for r, u, v in hits]
    for i, (r, y, z) in enumerate(hits):
        for a, u, v in hits[i + 1 :]:
            assert r != a or not y.overlaps(u) or not z.overlaps(v)
    assert (factor * turns) % 2 == (factor * returns) % 2 == 0
    T = sum(X[2::3]) * factor
    if witness is not None:
        witness.extend(arcs)
    return {
        "beta": X[-1].str(30),
        "period": T.str(30),
        "peaks": factor * turns // 2,
        "returns": factor * returns // 2,
        "mean": [(u * (1 + s) / 2 / T).str(20) for u in integral.entries()],
        "multipliers": [(lam**factor).str(20), ((s * D / lam) ** factor).str(20)],
        "max_error_upper": str((err + b(qr)).upper()),
        "beta_error_upper": str(abs(X[-1] - b(str(row["beta"]))).abs_upper()),
        "radius": radius,
        "qr": qr,
        "ratio_upper": str(ratio.upper()),
    }
