"""Verify the contact, its orientation and the itineraries near the excursion."""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.chua_flights.certify_chua_homoclinic_tangency import certify
from chua_infinite_components.chain import extrema
from torus_saddle import BASE, EXCURSION, TorusMap, b, saddle_center, samples


def run(digits=100, beta_shift="0"):
    config = {
        "source": BASE / "center.json",
        "map_factory": TorusMap,
        "saddle_center": saddle_center,
        "centered_local_derivative": True,
        "delta": "7e-8",
        "ra": "1e-14",
        "rb": "5e-14",
        "rv": "6e-11",
        "guards": {
            "a": "1.7247",
            "b": ".00025",
            "c": ".00047",
            "d": ".00027",
            "M": "4300",
            "P": ".00019",
            "L": ".001",
            "K": "3000",
            "Gamma": ".0003",
        },
        "map_description": "Upward first return P=H² at x=0 near the asymmetric five-peak saddle.",
    }
    report = certify(digits, beta_shift, config)
    if report["status"] != "passed":
        raise ArithmeticError(report["gates"])
    # The shared verifier labels elementary and squared multipliers by
    # their roles in the S08 half-return calculation. Here its elementary
    # map is already the ordinary return P.
    for name in ("fixed_parameter_saddle", "parameter_family_saddle"):
        info = report[name]
        for field in ("eigenvalues", "determinant"):
            info[field] = info.pop("half_" + field)
    for field in ("multipliers", "determinant"):
        del report["full_return_" + field]
    del report["elapsed_seconds"]
    del report["parameters"]
    assert report["return_iterations"] == EXCURSION == 22
    spec = report["parameter_family_saddle"]
    lam, nu = [b(x["ball"]) for x in spec["eigenvalues"]]
    assert b("-1.725208") < lam < b("-1.725207")
    assert b("-3e-9") < nu < b("-1e-9")
    assert b("2e-9") < b(spec["determinant"]["ball"]) < b("4e-9")
    assert b("4.7e12") < b(report["normal_curvature"]["ball"]) < b("4.9e12")
    assert b("2.086") < b(report["parameter_unfolding"]["ball"]) < b("2.088")
    report["guards"] = config["guards"]
    report["decimal_domains"] = {k: config[k] for k in ("delta", "ra", "rb", "rv")}
    return report


def count(digits, beta_shift="0"):
    flow, B, _, points = samples(digits, beta_shift)
    assert len(points) == EXCURSION + 1
    summary = []
    for i, point in enumerate(points):
        first, _, _, left = flow.half.evaluate(
            list(point.entries()), B, verify_path=True
        )
        _, _, _, right = flow.half.evaluate(list(first.entries()), B, verify_path=True)
        y = point[0, 0]
        assert b(".235") < y < b(".238")
        assert b(".239") < first[0, 0] < b(".241")
        if i - 1 == 19:
            assert b(".23675") < y < b(".23676")
        elif i - 1 == 21:
            assert y > b(".237")
        else:
            assert y < b(".2362")
        counts = []
        for arcs in (left, right):
            column = []
            for arc in arcs:
                A, c, _ = flow.half.matrices(B, arc["region"])
                column.append(extrema(A, arc["start"] - c, arc["duration"], 256))
                if arc["region"]:
                    x = flow.half.flow(A, c, arc["start"], arc["duration"] / 2)[0][0, 0]
                    assert x > b("1.5")
            assert column == [2, 1, 1, 1, 0], column
            counts.append(column)
        summary.append(
            {
                "chart": "local" if i == 0 else i - 1,
                "yz": [x.str(20) for x in point.entries()],
                "half_yz": [x.str(20) for x in first.entries()],
                "extrema": counts,
            }
        )
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the certificate")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digits", type=int, default=100)
    p.add_argument("--shift", default="0")
    args = p.parse_args()
    result = run(args.digits, args.shift)
    result["sections"] = count(args.digits, args.shift)
    print(json.dumps(result, indent=2))
