"""Reproduce the finite inequalities for every N >= 47 in chua-torus-width."""

import json
import sys
from pathlib import Path

from bounds import BETA, DISTANCE, EXCURSION, LAMBDA, MIN_RETURNS, WIDTH
from flint import arb as b

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_torus_saddle"))
sys.path.insert(1, str(Path(__file__).resolve().parents[2]))
from research.chua_flights.certify_chua_saddle import enclose_saddle, local_coordinates
from research.chua_flights.chua_interval_connection import connect
from torus_saddle import BASE, col, midpoint, saddle_center, setup, submatrix

SHOT = "3.577903087138424117918171881245809116809406026166188720861200042897145413231372156003521338140942806783753447774375798566170861e-14"


def advance(flow, V, W, p, beta, z):
    """Mean-value enclosure for one upward return in saddle coordinates."""
    state = p + V * z
    _, D, *_ = flow.evaluate(list(state.entries()), beta, order=1, verify_path=True)
    mid = p + V * midpoint(z)
    val = flow.evaluate(list(mid.entries()), beta, order=0, verify_path=True)[0]
    return W * (val - p) + (W * submatrix(D) * V) * (z - midpoint(z))


def check_branch(p, beta=None):
    """Match the selected fixed point to the original uniqueness box."""
    cert = json.loads((BASE / "certificate.json").read_text())
    bounds = cert["parameter_family_saddle"]["krawczyk"]["box"]
    for x, row in zip(p.entries(), bounds, strict=True):
        assert b(row["lower"]) < x < b(row["upper"])
    if beta is not None:
        beta0 = b(json.loads((BASE / "center.json").read_text())["beta"])
        assert abs(beta - beta0) < b("5e-14")


def anchor():
    f, V, a, _beta0 = setup(190)
    W = V.inv()
    beta = b(BETA)
    p, *_ = enclose_saddle(f, saddle_center(f, beta), beta, "1e-164", "1e-172")
    check_branch(p, beta)
    _, J, *_ = f.evaluate(list(p.entries()), beta, order=1, verify_path=True)
    tr = J[0, 0] + J[1, 1]
    lam = ((tr**2 - 4 * submatrix(J).det()).sqrt() - tr) / 2
    ell = 26
    xs = []
    for side in (-1, 0, 1):
        z = col([b(SHOT) + side * b("1e-63"), 0])
        for i in range(1, 2 * ell + EXCURSION + 1):
            z = advance(f, V, W, p, beta, z)
            if i <= ell or i >= ell + EXCURSION:
                assert all(abs(t) < b("5.6e-8") for t in z.entries())
            if i == ell:
                x, v = z.entries()
                assert abs(x - a) < b("1e-18") and abs(v) < b("1.4e-13")
                xs.append(x)
            if i == ell + EXCURSION:
                assert abs(z[1, 0]) < b("1.1e-11")
        assert abs(z[0, 0]) < b("5.147e-8")
        err = b("1e-12") * (b(".000271") / b("1.72469")) ** ell
        assert err < b("2e-111")
        gap = z[0, 0] * lam ** (-ell) * b(1, ".000043") + b(0, err)
        if side:
            assert gap > b("1e-102"), gap
        else:
            assert abs(gap) < b("1e-105"), gap
    assert xs[0] < xs[1] < xs[2] and xs[2] - xs[0] < b("3e-57")
    # At most half the bracket length to the nearer endpoint; use
    # max of the two shorter subintervals for the middle evaluation.
    assert all(xs[i + 1] - xs[i] < b("1.5e-57") for i in (0, 1))
    assert (b("1e-105") + b("4.769e12") * b("1.5e-57") ** 2 / 2) / 2 < b("5e-102")
    assert abs(lam - b(LAMBDA)) + 1400 * b("5e-102") < b("8e-99")


def excursion():
    f, V, a0, beta0 = setup(108)
    W = V.inv()
    beta = b(beta0, "5e-14")
    center = saddle_center(f, beta0)
    p0, pb0, pbb0, _ = enclose_saddle(f, center, beta0, "1e-70")
    p, pb, pbb, _ = enclose_saddle(f, center, beta, "1e-8")
    check_branch(p)
    check_branch(p0, beta0)
    assert b("5.14635380e-8") < b(a0, "1.8e-17") < b("5.14635381e-8")
    _, J, *_ = f.evaluate(list(p.entries()), beta)
    centered = W * submatrix(J) * V
    assert abs(centered[1, 0]) < b("1e-9")
    assert abs(centered[0, 0]) < b("1.726")
    # A thin strip contains all the local boundary-value trajectories.
    r = b("7e-8") / 32
    for i in range(-31, 32, 2):
        _, (F, G), _ = local_coordinates(f, p + V * col([i * r, 0]), beta, V, W, pb, r)
        for H in (F, G):
            for j in range(2):
                assert abs(H[j, 2]) < 350
                for l in range(2):
                    assert abs(H[j, l]) < 1000
        assert abs(G[0, 0]) < 140
    g, J0, _, refs = connect(
        f, a0, b(0), beta0, beta0, p0, pb0, pb0, pbb0, V, W, EXCURSION, verify_path=True
    )
    assert abs(g[0, 0]) < b("1e-31") and abs(J0[0, 0]) < b("1e-23")
    out, J, (U, S), _ = connect(
        f,
        b(a0, "1.8e-17"),
        b(0, "1.4e-13"),
        beta,
        beta0,
        p0,
        pb0,
        pb,
        pbb,
        V,
        W,
        EXCURSION,
        refs,
        verify_path=True,
    )
    assert abs(out[1, 0]) < b("1.1e-11")
    assert abs(J[0, 0]) < b(".00019") and abs(J[1, 0]) < b(".00028")
    assert abs(J[0, 1]) < b("6e-9") and abs(J[1, 1]) < b("6e-9")
    assert b("2.08674885") < J[0, 2] < b("2.08674893") and abs(J[1, 2]) < b("6e-8")
    assert b("4.76817e12") < U[0, 0] < b("4.76842e12")
    assert abs(U[0, 1]) < b("9e7") and abs(U[0, 2]) < b("8e8")
    assert all(abs(v) < b("8e8") for v in U.entries()[1:])
    assert all(abs(v) < b("2e8") for v in S.entries())
    assert J[0, 2] * b("5e-14") - abs(J[0, 0]) * b("1.8e-17") - abs(J[0, 1]) * b(
        "1.4e-13"
    ) - abs(g[0, 0]) > b("1.04e-13")
    assert U[0, 0] * b("1.8e-17") - abs(U[0, 1]) * b("1.4e-13") - abs(U[0, 2]) * b(
        "5e-14"
    ) - abs(J0[0, 0]) > b("3.3e-5")


def passage():
    """Product distortion in the local cross map, independent of length."""
    a, h, c, d, L, m, B = map(
        b, ("1.7247", ".00025", ".00047", ".00027", ".001", "1.72469", ".000271")
    )
    delta = b("7e-8")
    n = MIN_RETURNS - EXCURSION
    assert (
        n == 25 and a - h * L > m and a - c * L > m and d + c * L < B and d + h * L < B
    )
    assert max((c + d * L) / m, (h + d * L) / m) < L
    assert b("1e-9") / (m - d) < b("1e-9")
    assert b("1.726") + h * L < b("1.727")
    assert 1350 * (1 + L) + h * 1350 * (1 + L) ** 2 / (m - d - L * h) < 1400
    assert max(c + d * L, L) * delta < b("7e-8") / 32
    assert c * delta + d * delta < L * delta
    M = 1000
    assert (
        140 + M * (2 * L + L**2) + L * M * (1 + L) ** 2 + (d + L * h) * 3000
    ) / m**2 < 51
    X, Y = b("5.147e-8"), b("1.1e-11")
    assert b("1e-9") * X + 51 * X**2 / 2 < b("7e-14")
    gamma = b("4e-5")
    assert min(a - 1 - h, 1 - c - d) > b(".724")
    assert 350 * delta * (1 + L) < gamma * b(".724")
    assert max(4 * M, 4 * M * gamma + 700) < 6000 * b(".724")
    usum = (X + h * Y / (1 - d)) / (a - 1 - h * c / (1 - d))
    Z = b("7.11e-8")
    assert usum + (Y + c * usum) / (1 - d) < Z
    assert (L + M * (1 + L) ** 2 * Z / m) / (1 - B / m) < b(".00105")
    dev = (M * (1 + L) * Z + h * b(".00105")) / m
    assert dev < b(".000042") and 1 / (1 - dev) < b("1.000042")
    assert m ** (-n) < b("1.21e-6") and B**n < b("7e-90")
    assert (X + L * Y * B**n) * m ** (-n) < b("6.23e-14")
    assert b("1.04e-13") - L * Y - b("6.23e-14") > b("3e-14")
    assert b("7e-14") + B**n * (Y + L * delta) < b("1.4e-13")
    err = (
        b("1.000042") * L * Y * B**n
        + (1 + L) * b("6e-9") * (b("1.727") * B) ** n * (Y + L * delta)
    ) / b("5.14e-8")
    assert err + b(".000042") < b(".000043")


def closure():
    """Uniform estimates for the reduced closure P and Schur coordinate."""
    L, gamma = b(".001"), b("4e-5")
    fX, kY = b("1.21e-6"), b("7e-90")
    SX, SB, V = b(".00028"), b("6e-8"), b("6e-9")
    rho = 1 - kY * V
    vx, vb = (L + kY * SX) / rho, (gamma + kY * SB) / rho
    yx, yb = SX + V * vx, SB + V * vb
    assert vx < b(".00101") and vb < b(".000041")
    assert b("3.3e-5") - V * vx - fX - L * yx > b("3.1e-5")
    err = V * vb + gamma + L * yb
    assert b("2.08674885") - err > b("2.086708")
    assert b("2.08674893") + err < b("2.086789")
    for v, y in ((vx, yx), (vb, yb)):
        AS = b("2e8") * (1 + vx) * (1 + v)
        Bw = 6000 * (1 + yx) * (1 + y)
        vij = (Bw + kY * AS) / rho
        yij = AS + V * vij
        err = b("8e8") * (vx + v + vx * v) + V * vij + Bw + L * yij
        assert err < b("2e6")
        delta = (b(".00019") + SX) * V
        d_delta = (
            b("4.77e12") * V + b(".00019") * b("2e8") + b("8e8") * SX + V * b("2e8")
        ) * (1 + v)
        assert delta < b("1e-10") and d_delta < b("1e6")
        d_rho = 6000 * (1 + y) * V + kY * b("2e8") * (1 + v)
        dr = (6000 * (1 + y) * (1 + delta) + d_delta * kY) / rho + (
            fX + delta * kY
        ) * d_rho / rho**2
        assert dr < 7000
    assert b("1e-10") * (b("1.727") * b(".000271")) ** 25 / b(".999958") < b("1e-90")
    assert b(".999958") * (1 - b("1e-90")) / (1 + kY * V) > b(".999957")
    assert b("1.000042") * (1 + b("1e-90")) / rho < b("1.000043")
    assert b("2.1") * (fX + delta * kY) / rho < b("2.6e-6")
    err = b("2e6")  # Common bound checked for both second derivatives.
    assert b("4.76817e12") - err - b("2.1") * 7000 > b("4.76816e12")
    assert b("4.76842e12") + err + b("2.1") * 7000 < b("4.76843e12")
    assert b("8e8") + err + b("2.1") * 7000 < b("8.1e8")
    assert b("2.086708") - b("2.6e-6") * b("8.1e8") / b("4.76816e12") > 2


def prediction():
    n = MIN_RETURNS - EXCURSION
    m = b("1.72469")
    lo = b("5.14635380e-8") * b(".999957") / b("2.086789")
    hi = b("5.14635381e-8") * b("1.000043") / b("2.086708")
    denlo = b("4.76816e12") * b("2.086708") - b("2.6e-6") * b("8.1e8")
    denhi = b("4.76843e12") * b("2.086789") + b("2.6e-6") * b("8.1e8")
    assert 2 * b("1.000043") ** 2 / denlo < b("2.02e-13")
    assert hi + b("2.02e-13") * m ** (-n) < b("2.47e-8")
    e = n * 1400 * b("2.47e-8") * m ** (-n - 1)
    assert (n + 1) < n * m and e / (1 - e) < b("1e-9")
    r0, r1 = 1 - b("1e-9"), 1 + b("1e-9")
    d0, d1 = map(b, DISTANCE)
    w0, w1 = map(b, WIDTH)
    assert d0 < lo * r0 - b("2.02e-13") * r1 * m ** (-n)
    assert d1 > hi * r1 + b("2.02e-13") * r1 * m ** (-n)
    assert w0 < 2 * (b(".999957") * r0) ** 2 / denhi
    assert w1 > 2 * (b("1.000043") * r1) ** 2 / denlo
    assert w0 / d1**2 > b("330.37") and w1 / d0**2 < b("330.57")
    assert (w1 - w0) / (2 * w0) < b(".00016") and (d1 - d0) / (2 * d0) < b(".00007")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the inequalities")
    excursion()
    passage()
    closure()
    prediction()
    print("Saddle and excursion jets, closure and uniform bounds passed", flush=True)
    anchor()
    print("Tangency and unstable multiplier enclosures passed")
