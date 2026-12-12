"""Select a certified Chua window and launch by torus knot, return count or genus."""

import argparse
import json
from math import isqrt
from operator import index
from pathlib import Path

from bounds import MIN_RETURNS, enclosures

RESULTS = Path(__file__).resolve().parents[2] / "results"
EXAMPLES = (47, 48, 62, 63, 75, 101, 201)


def indices(N):
    N = index(N)
    if N < 4:
        raise ValueError("This construction starts at N = 4")
    return N // 2, -(N if N % 2 else N - 1)


def from_knot(p, q):
    """Normalize interchange of the two axes and simultaneous sign change."""
    p, q = index(p), index(q)
    a, b = sorted((abs(p), abs(q)))
    if a < 2 or abs(b - 2 * a) != 1:
        raise ValueError("Outside this family. Other Chua knots can still exist.")
    return max(2 * a, b), p * q > 0


def from_genus(g):
    g = index(g)
    if g < 1:
        raise ValueError("This family has positive genus")
    N = 3 + isqrt(4 * g - 1)
    if (N - 2) ** 2 // 4 != g:
        raise ValueError("That genus does not occur in this family")
    return N


def negate(value):
    if isinstance(value, int):
        return -value
    return value[1:] if value.startswith("-") else "-" + value


def catalog():
    """Use only the original decimal strings, including for large periods."""
    finite = json.loads((RESULTS / "chua-torus-windows/windows.json").read_text())
    long = json.loads((RESULTS / "chua-torus-width/launches.json").read_text())
    return {row["N"]: row for row in long["extra"] + finite}


def design(N, mirror=False, solve=False):
    p, q = indices(N)
    out = {
        "N": N,
        "peaks": 5 * N,
        "switches": 8 * N,
        "symmetric": False,
        "torus": [p, -q if mirror else q],
        "genus": (N - 2) ** 2 // 4,
        "alpha": "9",
        "m0": "-8/7",
        "m1": "-5/7",
        "gamma": "0",
    }
    item = catalog().get(N)
    if N >= MIN_RETURNS:
        offset, outer, width = enclosures(N)
        out["prediction"] = {
            "beta_minus_tangency": offset.str(10, more=True),
            "outer_beta_only": outer.str(115),
            "width": width.str(10, more=True),
        }
        if solve and item is None:
            from target import certify

            item = certify(N)
    if item is None:
        out["note"] = "Only an outer enclosure. Use --solve for an interior setting."
        return out
    out["window"] = {
        k: item[k]
        for k in ("beta_lower", "beta_upper", "width", "center_beta", "center_radius")
    }
    for k in (
        "short_beta",
        "min_places",
        "binary64_inside",
        "lower_sign",
        "upper_sign",
    ):
        if k in item:
            out["window"][k] = item[k]
    if N > 61:
        out["window"].update(binary64_inside=False, lower_sign=-1, upper_sign=1)
    state = {k: negate(item[k]) if mirror else item[k] for k in ("x", "y", "z")}
    radius = item["state_radius"] if "state_radius" in item else item["section_radius"]
    out["launch"] = dict(beta=item["beta"], **state, yz_radius=radius)
    if "period" in item:
        out["launch"]["approximate_period"] = item["period"]
    out["note"] = (
        "Hold beta and x fixed at launch. Vary y and z independently within yz_radius. The center_beta tolerance applies separately."
    )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "indices", nargs="*", type=int, metavar="index", help="p q in T(p,q), with sign"
    )
    parser.add_argument("--returns", type=int, help="number of upward zero crossings")
    parser.add_argument("--genus", type=int, help="Seifert genus of the desired member")
    parser.add_argument(
        "--mirror", action="store_true", help="invert all state coordinates"
    )
    parser.add_argument(
        "--solve",
        action="store_true",
        help="compute a missing interior launch by interval shooting",
    )
    args = parser.parse_args()
    if bool(args.indices) + (args.returns is not None) + (
        args.genus is not None
    ) != 1 or len(args.indices) not in (0, 2):
        parser.error("Choose p q, --returns N or --genus g")
    try:
        if args.indices:
            N, mirror = from_knot(*args.indices)
        elif args.genus is not None:
            N, mirror = from_genus(args.genus), False
        else:
            N, mirror = args.returns, False
        print(
            json.dumps(
                design(N, mirror ^ args.mirror, args.solve), indent=2, allow_nan=False
            )
        )
    except (
        ValueError,
        ArithmeticError,
        ImportError,
        RuntimeError,
        AssertionError,
    ) as err:
        parser.error(str(err) or "No certificate obtained at this precision")
