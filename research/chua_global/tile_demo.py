"""Reproduce a connected graph of genuine anchors without a flight itinerary."""

import json
from pathlib import Path

from flint import arb as b
from flint import ctx
from flow import adaptive
from levels import Q, attempt, number

ROOT = Path(__file__).resolve().parents[2] / "results"


def example():
    row = next(
        r
        for r in json.loads((ROOT / "chua-design/index.json").read_text())
        if r["id"] == "K3"
    )
    center = list(
        map(
            number,
            [
                row["x"],
                row["y"],
                row["z"],
                9,
                row["beta"],
                "-9/7",
                "18/7",
                row["period"],
            ],
        )
    )
    j = 94
    depth = 145
    r = Q(1, 2**j)
    h = r**3 / 16
    box = [[v, v] for v in center]
    box[4] = [center[4] - 3 * h / 2, center[4] + 3 * h / 2]
    result = attempt(Q(1, 20), Q(1, 10), j, depth, box, rational=False)
    if (
        result["status"] != "covered"
        or len(result["active"]) != 3
        or len({v["group"] for v in result["active"]}) != 1
    ):
        raise ArithmeticError("failed to glue three anchors")
    with ctx.workprec(450):
        # The central anchor satisfies all three residual equations at
        # fixed x=1 with the stated radius bound. Exclude all repetitions.
        w = [b(v) + b(0, b(r * r) / 8) for v in center]
        n = 2
        while 2 * n / b(15) <= w[7] or (2 * n / b(15)).overlaps(w[7]):
            Y, _ = adaptive(w[:3], w[3:7], w[7] / n, 64)
            if all(y.overlaps(x) for y, x in zip(Y, w[:3])):
                raise ArithmeticError("repetition not excluded")
            n += 1
    result.update(anchor_error=str(r * r / 8), last_divisor=n - 1)
    return result


if __name__ == "__main__":
    print(json.dumps(example(), indent=2))
