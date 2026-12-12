"""Certified width for a target transverse spectral radius on the Chua torus line."""

import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from flint import arb as b
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_torus_width"))
from bounds import EXCURSION, MIN_RETURNS, WIDTH, enclosures
from design import catalog, indices


def verify_constants():
    """Exact rational inequalities, downstream of verify_width.py."""
    if not __debug__:
        raise RuntimeError("Enable assertions for the certificate")
    lo = F("4.76816e12") * F("2.086708") - F("2.6e-6") * F("8.1e8")
    hi = F("4.76843e12") * F("2.086789") + F("2.6e-6") * F("8.1e8")
    upper = F("1.000043")
    sigma = F("1.72469") ** -25
    db = 2 * upper**2 / lo
    dx = (upper + F("8.1e8") * db * sigma) / F("4.76816e12")
    assert sigma < F("1.21e-6")
    assert db < F("2.02e-13")
    assert dx + db * sigma < F("2.2e-13")
    assert 6000 * F("1.00029") < 7000
    dD = (
        (F("1e6") * F("7e-90") + 7000 * (F("1e-10") + F("1e-90")))
        * (dx + db * sigma)
        / F(".999958")
    )
    assert dD < F("2e-19")
    shift = F("1e-90") / F("1e-12")
    assert dD / F("1e-12") < F("2e-7")
    assert shift / F("1e-12") <= F("1e-66")
    assert F(WIDTH[0]) < 2 * (F(".999957") * (1 - F("1e-9"))) ** 2 / hi
    assert 2 * (upper * (1 + F("1e-9"))) ** 2 / lo * (1 + F("1e-66")) < F(WIDTH[1])
    assert F(WIDTH[0]) / F(WIDTH[1]) > F(".99969")
    assert F(WIDTH[1]) / F(WIDTH[0]) < F("1.00031")


def rate(N, radius="0.1", solve=False):
    """Interior beta if endpoint bounds leave room. No basin assertion."""
    verify_constants()
    rho = F(radius)
    if not F("1e-12") <= rho < 1:
        raise ValueError("use 1e-12 <= radius < 1")
    if N < MIN_RETURNS:
        raise ValueError(f"requires at least {MIN_RETURNS} upward returns")
    p, q = indices(N)
    with ctx.workdps(145):
        _, _, width = enclosures(N)
        z = b(rho.numerator) / b(rho.denominator)
        out = {
            "N": N,
            "torus": [p, q],
            "peaks": 5 * N,
            "radius_limit": str(rho),
            "width": (z * width).str(10, more=True),
            "setting": None,
        }
    row = catalog().get(N)
    if row is None and solve:
        from target import certify

        row = certify(N)
    if row is None:
        out["note"] = "Width only. Try --solve for endpoint enclosures."
        return out
    with ctx.workdps(max(145, N - EXCURSION + 80)):
        z = b(rho.numerator) / b(rho.denominator)
        fold = b(row["beta_upper"])
        # Every q_s in [-rho,rho] satisfies the requested radius inequality.
        # Integrate the uniform derivative from each of these values to 1.
        left = fold - width * (1 + z) ** 2 / 4
        right = fold - width * (1 - z) ** 2 / 4
        if not left < right:
            out["note"] = (
                "Width certified. Endpoint uncertainty prevents this setting test."
            )
            return out
        beta = (left.upper() + right.lower()) / 2
        tol = (right.lower() - left.upper()) * b(".499")
        center = beta.mid().str(ctx.dps - 20, radius=False, more=True)
        allowed = tol.mid().str(10, radius=False, more=True)
        if not left < b(center) - b(allowed) < b(center) + b(allowed) < right:
            raise ArithmeticError("rounded setting does not pass")
        out["setting"] = {"beta": center, "beta_radius": allowed}
        out["note"] = (
            "Classical line. The selected continued cycle and its mirror have both "
            "transverse multipliers within the radius limit. Initial states at "
            "other beta values have no automatic guarantee here."
        )
        return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int)
    parser.add_argument("--radius", default="0.1", help="decimal or rational number")
    parser.add_argument(
        "--solve", action="store_true", help="try a missing fold enclosure"
    )
    args = parser.parse_args()
    try:
        print(json.dumps(rate(args.N, args.radius, args.solve), indent=2))
    except (ValueError, ArithmeticError, AssertionError, RuntimeError) as err:
        parser.error(str(err) or "No certificate obtained")
