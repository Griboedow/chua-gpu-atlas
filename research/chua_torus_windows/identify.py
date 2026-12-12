"""Find the only possible alternating S08 window for a decimal beta."""

import argparse
import json
import sys
from decimal import Decimal
from pathlib import Path

from flint import arb as b
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_torus_width"))
from bounds import BETA, DISTANCE, EXCURSION, LAMBDA, enclosures
from design import catalog, indices

COEFFICIENT = "2.46621e-8"


def estimate(distance):
    """Interval extension of the real index before rounding."""
    return EXCURSION + (b(COEFFICIENT) / distance).log() / b(LAMBDA, "8e-99").log()


def identify(beta, solve=False):
    """Classify membership only on the chosen pair of classical branches."""
    if not isinstance(beta, str) or not Decimal(beta).is_finite():
        raise ValueError("Supply the decimal parameter as a finite string")
    if not 14 < Decimal(beta) < Decimal("14.7"):
        return {"status": "outside"}
    with ctx.workdps(145):
        value = b(str(Decimal(beta)))
        offset = value - b(BETA, "5e-102")
        records = catalog()
        distance = abs(offset)
        candidate = None
        if distance > 0:
            x = estimate(distance)
            candidate = 4 if x < b("4.5") else (x + b(0.5)).floor().unique_fmpz()
        if candidate is None:
            # Even without a resolved sign we can exclude a finite prefix.
            if any(
                not (
                    value < b(records[n]["beta_lower"])
                    or value > b(records[n]["beta_upper"])
                )
                for n in range(4, 62)
            ):
                return {"status": "unresolved"}
            upper = distance.abs_upper()
            largest, _, _ = enclosures(62)
            if distance > abs(largest):
                return {"status": "outside"}
            limit = (
                EXCURSION + (b(DISTANCE[0]) / upper).log() / b(LAMBDA, "8e-99").log()
            )
            return {
                "status": "unresolved",
                "excluded_through": max(61, int(limit.lower().floor().unique_fmpz())),
            }
        n = max(4, int(candidate))
        if (-1) ** n * offset < 0:
            return {"status": "outside"}
        record = records.get(n)
        if record is None:
            _, location, _ = enclosures(n)
            if not location.overlaps(value):
                return {"status": "outside"}
            if solve:
                from target import certify

                record = certify(n)
        if record is not None:
            lo, hi = b(record["beta_lower"]), b(record["beta_upper"])
            if lo < value < hi:
                p, q = indices(n)
                return {
                    "status": "strict",
                    "N": n,
                    "peaks": 5 * n,
                    "torus_pair": [[p, q], [p, -q]],
                }
            if value < lo or value > hi:
                return {"status": "outside"}
        return {"status": "candidate", "candidate_N": n}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("beta", help="exact decimal setting on the classical line")
    parser.add_argument(
        "--solve", action="store_true", help="try to enclose missing endpoints"
    )
    args = parser.parse_args()
    try:
        print(json.dumps(identify(args.beta, args.solve), indent=2))
    except (ValueError, ArithmeticError, AssertionError, RuntimeError) as err:
        parser.error(str(err) or "No certificate at this precision")
