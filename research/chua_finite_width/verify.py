"""Reproduce the interval estimates used in results/chua-finite-width."""

import json
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from research.chua_flights.certify_chua_saddle import (
    enclose_saddle,
    local_coordinates,
    saddle_center,
    submatrix,
)
from research.chua_flights.chua_interval_connection import connect
from research.chua_flights.chua_interval_map import IntervalHalfMap, col, midpoint
from predict import BETA, DISTANCE, EXCURSION, LAMBDA, MIN_PERIOD, WIDTH

BASE = Path(__file__).resolve().parents[2] / "results/chua-layer-infinity"
SHOT = "-1.7254301241312839257697209394825449262380492288504693998052336947603438208531828984702200887144709306213212256652680711097058113990257427696e-13"


def setup(digits):
    flow = IntervalHalfMap(digits)
    cfg = json.loads((BASE / "connection-center.json").read_text())
    assert cfg["iterations"] == EXCURSION == 27
    coords = json.loads((BASE / "local-certificate.json").read_text())["coordinates"]

    def exact(x):
        y = b(x.split()[0].lstrip("["))
        assert b(x).contains(y)
        return y

    return (
        flow,
        mat([[exact(x) for x in r] for r in coords]),
        b(cfg["a"]),
        b(cfg["beta"]),
    )


def check_branch(p, beta):
    """Tie all point and interval shots to the original uniqueness box."""
    cert = json.loads((BASE / "local-certificate.json").read_text())
    box = cert["parameter_family_saddle"]["krawczyk"]["box"]
    for x, bounds in zip([beta, *p.entries()], [cert["beta"], *box], strict=True):
        assert b(bounds["lower"]) < x < b(bounds["upper"])


def advance(flow, V, W, p, beta, z):
    """Enclose one signed return by a mean value form in the fixed chart."""
    state = p + V * z
    _, derivative, *_ = flow.evaluate(
        list(state.entries()), beta, order=1, verify_path=True
    )
    center = p + V * midpoint(z)
    val = flow.evaluate(list(center.entries()), beta, order=0, verify_path=True)[0]
    return W * (val - p) + (W * submatrix(derivative) * V) * (z - midpoint(z))


def anchor():
    """Three finite segments bracket the minimum of the exact normal gap."""
    flow, V, a, beta0 = setup(190)
    W = V.inv()
    beta = b(BETA)
    assert abs(beta - beta0) < b("1e-14")
    p, *_ = enclose_saddle(
        flow, saddle_center(flow, beta), beta, "1e-170", inflation_floor="1e-176"
    )
    check_branch(p, beta)
    _, J, *_ = flow.evaluate(list(p.entries()), beta, order=1, verify_path=True)
    tr = J[0, 0] + J[1, 1]
    lam = ((tr**2 - 4 * submatrix(J).det()).sqrt() - tr) / 2
    ell = 26
    xs = []
    for side in (-1, 0, 1):
        z = col([b(SHOT) + side * b("1e-63"), 0])
        for i in range(1, 2 * ell + EXCURSION + 1):
            z = advance(flow, V, W, p, beta, z)
            if i <= ell or i >= ell + EXCURSION:
                assert all(abs(t) < b("8e-8") for t in z.entries())
            if i == ell:
                x, v = z.entries()
                assert abs(x - a) < b("1e-17") and abs(v) < b("1e-12")
                xs.append(x)
            if i == ell + EXCURSION:
                assert abs(z[1, 0]) < b("2e-13")
        t = z[0, 0]
        assert abs(t) < b("7.46e-8")
        # Cut off both manifolds after ell steps. The terminal abscissa
        # contributes lambda^(-ell) times the passage distortion below.
        error = b("1.01e-10") * (b(".000321") / b("1.64689")) ** ell
        assert error < b("4e-107")
        gap = t * lam ** (-ell) * b(1, ".000108") + b(0, error)
        if side:
            assert gap > b("1e-103")
        else:
            assert abs(gap) < b("1e-104")
    assert xs[0] < xs[1] < xs[2] and xs[2] - xs[0] < b("1e-57")
    assert (b("1e-104") + b("2.13e13") * b("1e-57") ** 2 / 2) / b("3.37285") < b(
        "4e-102"
    )
    assert abs(lam - b(LAMBDA)) + 210 * b("4e-102") < b("1e-99")


def excursion():
    """Recompute first and second derivatives on the smaller excursion box."""
    flow, V, x, beta = setup(100)
    W = V.inv()
    B = b(beta, "5e-14")
    center = saddle_center(flow, beta)
    p0, pb0, pbb0, _ = enclose_saddle(
        flow, center, beta, "1e-65", inflation_floor="1e-70"
    )
    p, pb, pbb, _ = enclose_saddle(flow, center, B, "1e-8")
    check_branch(p0, beta)
    check_branch(p, B)
    A, h, _ = local_coordinates(flow, p, B, V, W, pb, b("1e-7"))
    assert A[0, 0] < -b("1.6469") and abs(A[0, 1]) < b(".00035")
    assert abs(A[1, 0]) < b(".00024") and abs(A[1, 1]) < b(".00032")
    for H in h:
        for i in range(2):
            assert abs(H[i, 2]) < 205
            for j in range(2):
                assert abs(H[i, j]) < 1500
    assert abs(h[1][0, 0]) < 800
    A, _, _ = local_coordinates(flow, p, B, V, W, pb, b("1e-13"))
    assert abs(A[1, 0]) < b("1e-8") and abs(A[0, 0]) < b("1.649")
    out0, J0, _, refs = connect(
        flow, x, b(0), beta, beta, p0, pb0, pb0, pbb0, V, W, EXCURSION, verify_path=True
    )
    x_box, beta_box = b(x, "2e-17"), b(beta, "4e-14")
    assert x.contains(x_box.mid()) and beta.contains(beta_box.mid())
    out, J, (U, S), _ = connect(
        flow,
        x_box,
        b(0, "1e-12"),
        beta_box,
        beta,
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
    assert b("7.45837888e-8") < -x_box < b("7.45837891e-8")
    assert abs(out[1, 0]) < b("2e-13")
    assert abs(J[0, 0]) < b(".00065") and abs(J[1, 0]) < b(".00057")
    assert abs(J[0, 1]) < b("1e-8") and abs(J[1, 1]) < b("1e-8")
    assert b("3.37296530") < J[0, 2] < b("3.37296540") and abs(J[1, 2]) < b("3e-8")
    assert all(abs(t) < b("1e9") for t in S.entries())
    assert all(abs(t) < b("1.1e9") for t in U.entries()[1:])
    assert b("2.120092e13") < U[0, 0] < b("2.120234e13")
    assert abs(U[0, 1]) < b("1.74e8")
    # Signed lower margins on the two pairs of faces, by integration
    # from the exact decimal center.
    assert abs(out0[0, 0]) < b("2e-36") and abs(J0[0, 0]) < b("1e-27")
    assert J[0, 2] * b("4e-14") - abs(J[0, 0]) * b("2e-17") - abs(J[0, 1]) * b(
        "1e-12"
    ) - abs(out0[0, 0]) > b("1.34e-13")
    assert U[0, 0] * b("2e-17") - abs(U[0, 1]) * b("1e-12") - abs(U[0, 2]) * b(
        "4e-14"
    ) - abs(J0[0, 0]) > b(".00020")


def passage():
    """Length-independent derivative estimates and product distortion."""
    a, h, c, d, L, m, B = map(
        b, ("1.6469", ".00035", ".00024", ".00032", ".001", "1.64689", ".000321")
    )
    M = 1500
    assert a - h * L > m and d + c * L < B
    assert (c + d * L) / m < L and (h + d * L) / (a - L * c) < L
    assert b("1e-8") / (m - d) < b("1e-8")
    assert (
        800 + M * (2 * L + L**2) + L * M * (1 + L) ** 2 + (d + L * h) * 2000
    ) / m**2 < 300
    X, Y = b("7.46e-8"), b("2e-13")
    assert b("1e-8") * X + 150 * X**2 < b("9e-13")
    assert b("1.649") + h * L < b("1.65")
    slope_prime = 205 * (1 + L) ** 2 / (m - d - L * h)
    assert 205 * (1 + L) + h * slope_prime < 210
    gamma = b(".0001")
    assert a - 1 - h > b(".646") and 1 - c - d > b(".646")
    assert b("4.1e-5") < b(".646") * gamma
    assert max(4 * M, 4 * M * gamma + 2 * 205) < 10000 * b(".646")
    usum = (X + h * Y / (1 - d)) / (a - 1 - h * c / (1 - d))
    assert usum + (Y + c * usum) / (1 - d) < b("1.16e-7")
    Z = b("1.16e-7")
    assert (L + M * (1 + L) ** 2 * Z / m) / (1 - (d + L * h) / m) < b(".0012")
    deviation = (M * (1 + L) * Z + h * b(".0012")) / m
    assert deviation < b(".000107") and 1 / (1 - deviation) < b("1.000108")
    n = MIN_PERIOD - EXCURSION
    assert n == 27
    assert m ** (-n) < b("1.42e-6") and B**n < b("1e-90")
    assert (X + L * Y * B**n) * m ** (-n) < b("1.06e-13")
    assert b("1.34e-13") - L * Y - b("1.06e-13") > b("1.2e-14")
    # Stable and unstable truncations when comparing the closure with g.
    assert b("9e-13") + B**n * (Y + b("1e-10")) < b("1e-12")
    relative = (
        L * Y * B**n * b("1.000108")
        + (1 + L) * b("1e-8") * (b("1.65") * B) ** n * (Y + b("1e-10"))
    ) / b("7.45e-8")
    assert relative + b(".000108") < b(".00011")


def closure():
    """Triangle inequalities for the reduced equations and their derivatives."""
    L, gamma = b(".001"), b(".0001")
    fX, kY = b("1.42e-6"), b("1e-90")
    SX, SB, V = b(".00057"), b("3e-8"), b("1e-8")
    rho = 1 - kY * V
    vx, vb = (L + kY * SX) / rho, (gamma + kY * SB) / rho
    yx, yb = SX + V * vx, SB + V * vb
    assert vx < b(".00101") and vb < b(".000101")
    assert yx < b(".00058") and yb < b("3.1e-8")
    assert b(".00020") - V * vx - fX - L * yx > b(".00015")
    assert b(".00065") + V * vx + fX + L * yx < b(".001")
    pb_err = V * vb + gamma + L * yb
    assert b("3.37296530") - pb_err > b("3.37285")
    assert b("3.37296540") + pb_err < b("3.37308")
    # Common estimates for the pairs (X,X), (X,beta).
    for v, y in ((vx, yx), (vb, yb)):
        AS = b("1e9") * (1 + vx) * (1 + v)
        Bw = 10000 * (1 + yx) * (1 + y)
        vij = (Bw + kY * AS) / rho
        yij = AS + V * vij
        err = b("1.1e9") * (vx + v + vx * v) + V * vij + Bw + L * yij
        assert b("2.120092e13") - err > b("2.12009e13")
        assert b("2.120234e13") + err < b("2.12024e13")
        assert b("1.1e9") + err < b("2e9")
        # Total derivatives after substitution, in X or beta.
        delta = (b(".00065") + SX) * V
        d_delta = (
            b("2.13e13") * V + b(".00065") * b("1e9") + b("1.1e9") * SX + V * b("1e9")
        ) * (1 + v)
        assert delta < b("1e-9") and d_delta < b("1e14")
        d_rho = 10000 * (1 + y) * V + kY * b("1e9") * (1 + v)
        dr = (10000 * (1 + y) * (1 + delta) + d_delta * kY) / rho + (
            fX + delta * kY
        ) * d_rho / rho**2
        assert dr < 20000
    assert b("1e-9") * (b("1.65") * b(".000321")) ** 27 / b(".999892") < b("1e-70")
    assert b(".999892") * (1 - b("1e-70")) / (1 + kY * V) > b(".99989")
    assert b("1.000108") * (1 + b("1e-70")) / rho < b("1.00011")
    assert b("2.1") * (fX + delta * kY) / rho < b("3e-6")
    assert b(".00015") > b("3e-6")
    assert b("2.12009e13") - b("2.1") * 20000 > b("2.12e13")
    assert b("2e9") + b("2.1") * 20000 < b("2.01e9")
    assert b("3.37285") - b("3e-6") * b("2.01e9") / b("2.12e13") > 3


def prediction():
    """Fold, integrated width and transfer to the tangency eigenvalue."""
    n = MIN_PERIOD - EXCURSION
    m = b("1.64689")
    lo = b("7.45837888e-8") * b(".99989") / b("3.37308")
    hi = b("7.45837891e-8") * b("1.00011") / b("3.37285")
    denlo = (b("2.12009e13") - b("2.1") * 20000) * b("3.37285") - b("3e-6") * b(
        "2.01e9"
    )
    denhi = (b("2.12024e13") + b("2.1") * 20000) * b("3.37308") + b("3e-6") * b(
        "2.01e9"
    )
    assert 2 * b("1.00011") ** 2 / denlo < b("3e-14")
    assert hi + b("3e-14") * m ** (-n) < b("2.22e-8")
    # Include the extra fold tolerance in the bisection construction.
    e = n * 210 * (b("2.22e-8") + b("2.7e-19")) * m ** (-n - 1)
    assert (n + 1) < n * m and e / (1 - e) < b("1e-9")
    ratio_min, ratio_max = 1 - b("1e-9"), 1 + b("1e-9")
    d0, d1 = map(b, DISTANCE)
    w0, w1 = map(b, WIDTH)
    assert d0 < lo * ratio_min - b("3e-14") * ratio_max * m ** (-n)
    assert d1 > hi * ratio_max + b("3e-14") * ratio_max * m ** (-n)
    assert w0 < 2 * (b(".99989") * ratio_min) ** 2 / denhi
    assert w1 > 2 * (b("1.00011") * ratio_max) ** 2 / denlo
    est = b("2.796715e-14")
    assert b("2.7e-14") < w0
    assert est * (1 - b("1e-6")) * ratio_min**2 / w1 > b(".99969")
    assert est * (1 + b("1e-6")) * ratio_max**2 / w0 < b("1.00031")
    assert b(".998") * b("1.00031") + b("1e-5") < 1
    assert b(".002") * b(".99969") > b("1e-5")
    assert b(".996") * b(".99969") > b(".994")
    assert w0 / d1**2 > b("57.16") and w1 / d0**2 < b("57.24")
    assert (w1 - w0) / (2 * w0) < b(".0003") and (d1 - d0) / (2 * d0) < b(".00015")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable all certificate checks")
    excursion()
    passage()
    closure()
    prediction()
    print("Excursion jets, local passage and uniform bounds passed", flush=True)
    anchor()
    print("Three 79-step shots and the tangency enclosures passed")
