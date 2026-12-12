"""Fixed-decimal beta check, independent of the quadratic homotopy."""

import itertools

from enclose import certify
from flint import arb, ctx
from model import forecast, order


def check(row, chart, word):
    ctx.dps = 125
    plan = forecast(word, chart)
    seq = row["regions"][::2]
    assert len(seq) == 2 * len(word)
    assert row["regions"][1::2] == [0] * len(seq)
    assert seq == [(-1) ** (j // 2) for j in range(len(seq))]
    assert row["inv"] == (-1) ** len(word)
    root = {
        "beta": row["beta"],
        "starts_yz": [p[1:] for p in row["states"]],
        "times": row["t"],
    }
    proof = certify(
        {"code": seq, "symmetric": row["inv"] == -1}, root, qr="1e-62", br="1e-85"
    )
    assert proof["full_period_x_maxima"] == plan["peaks"]
    assert proof["upward_returns"] == plan["upward_returns"]
    assert (2 if plan["symmetric"] else 1) * len(seq) == plan["outer_visits"]
    assert set(seq) == {-1, 1}
    t = arb(proof["trace_signed"])
    det = arb(proof["determinant_signed"])
    rho = (abs(t) + (t * t - 4 * det).sqrt()) / 2
    if row["inv"] == -1:
        rho = rho**2
    assert abs(rho - plan["radius"]) < arb("1e-12"), rho
    assert abs(arb(proof["full_period"]) - arb(row["period"])) < arb("1e-12")
    # x=0 immediately preceding the first exterior flight is the C position.
    sections = proof["normalized_y"]
    assert [len(g) for g in sections] == [0, 0, 0, 1] * len(word)
    y = [arb(g[0]) for g in sections if g]
    y = y[-1:] + y[:-1]
    inds = order(word)
    ordered = all(y[i] > y[j] for i, j in itertools.pairwise(inds))
    observed = "C" + "".join(
        "L" if v < y[0] else "R" if v > y[0] else "?" for v in y[1:]
    )
    return {
        "period": proof["full_period"],
        "rho": rho.str(18),
        "peaks": proof["full_period_x_maxima"],
        "returns": proof["upward_returns"],
        "ordered": ordered,
        "observed": observed,
        "ratio": proof["krawczyk_ratio_upper"],
    }
