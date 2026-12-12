"""Combine independently generated forecasts and checks. No fitting."""

import argparse
import csv
import json
from pathlib import Path

from flint import arb as b
from flint import ctx


def read(path):
    data = json.loads(path.read_text())
    rows = {r["id"]: r for r in data}
    assert rows and len(rows) == len(data)
    return rows


def summary(marker, edges):
    m = marker["marker"]
    w = edges["window"]
    left, right = [w[k] for k in ("lower", "upper")]
    lo, hi = b(left["enclosure"]), b(right["enclosure"])
    assert lo < b(m["beta"]) < hi
    assert b(m["ratio_upper"]) < 1 and all(
        b(v["ratio_upper"]) < 1 for v in (left, right)
    )
    return {
        "marker": m["beta"],
        "period": m["period"],
        "peaks": m["peaks"],
        "returns": m["returns"],
        "lower": left["enclosure"],
        "upper": right["enclosure"],
        "event_lo": left["event"],
        "event_hi": right["event"],
        "separation": (hi - lo).str(15),
        "d_alpha": w["gradient"][0],
        "d_m0": w["gradient"][1],
        "d_m1": w["gradient"][2],
    }


def merge(base, edges, forecast, checks, shift_edges, knots, shift_knots):
    ctx.dps = 100
    assert all(
        r.keys() == base.keys()
        for r in (edges, forecast, checks, shift_edges, knots, shift_knots)
    )
    for k in sorted(base):
        a = summary(base[k], edges[k])
        u = summary(checks[k], shift_edges[k])
        f = forecast[k]
        v = checks[k]["marker"]
        proof = checks[k]["fixed"]
        assert b(proof["krawczyk_ratio_upper"]) < 1
        assert (
            f["offsets"]
            == checks[k]["offsets"]
            == shift_edges[k]["offsets"]
            == shift_knots[k]["offsets"]
        )
        assert f["beta"] == checks[k]["beta"]
        assert proof["full_period_x_maxima"] == v["peaks"] == f["peaks"]
        assert proof["upward_returns"] == v["returns"]
        assert b(u["lower"]) < b(str(f["beta"])) < b(u["upper"])
        assert knots[k]["status"] == shift_knots[k]["status"] == "certified"
        assert knots[k]["knot"] == shift_knots[k]["knot"] != "unresolved"
        assert b(knots[k]["beta"]).overlaps(b(a["marker"]))
        assert b(shift_knots[k]["beta"]).overlaps(b(u["marker"]))
        assert (a["peaks"], a["returns"]) == (u["peaks"], u["returns"])
        yield dict(
            id=k,
            inv=base[k]["inv"],
            knot=knots[k]["knot"],
            **a,
            predicted_beta=f["beta"],
            predicted_period=f["period"],
            steps=f["steps"],
            beta_error_bound=b(v["beta_error_upper"]).str(9),
            shooting_error_bound=b(v["max_error_upper"]).str(9),
            fixed_beta_ratio=b(proof["krawczyk_ratio_upper"]).str(9),
            **{"shift_" + key: value for key, value in u.items()},
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in [
        "base",
        "edges",
        "forecast",
        "checks",
        "shift_edges",
        "knots",
        "shift_knots",
    ]:
        p.add_argument(name, type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    output = args.out
    del args.out
    rows = list(merge(**{k: read(v) for k, v in vars(args).items()}))
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), "rows")
    for key in ("beta_error_bound", "shooting_error_bound"):
        print(key, max((float(b(r[key]).upper()), r["id"]) for r in rows))
