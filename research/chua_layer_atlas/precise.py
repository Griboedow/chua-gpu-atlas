"""Higher-precision Taylor prediction of a real multiplier marker.

This evaluates the trace equation on a complex circle. No target solve is
performed. These are numerical forecasts even though Arb is used.
"""

import argparse
import json
import sys
from pathlib import Path

from flint import acb as C
from flint import acb_mat as M
from flint import arb as R
from flint import arb_mat as B
from flint import ctx

from validate import data, shifted

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from polish import equations


def residual(p, fields, word, s, lam):
    a, m0, m1 = fields
    matrices = [M([[-a * (1 + m), a, 0], [1, -1, 1], [0, -p[-1], 0]]) for m in (m0, m1)]
    eq = M([[(m1 - m0) / (1 + m1)], [0], [-(m1 - m0) / (1 + m1)]])
    L = len(word) * 2
    X = [M([[word[i // 2]], [p[3 * i]], [p[3 * i + 1]]]) for i in range(L)]
    X.append(X[0] * s)
    mon = M([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    trace_integral = C(0)
    out = []
    for i in range(L):
        A = matrices[1 - i % 2]
        t = p[3 * i + 2]
        E = (A * t).exp()
        mon = E * mon
        trace_integral += A.trace() * t
        c = eq * (word[i // 2] if i % 2 == 0 else 0)
        out.extend((E * (X[i] - c) + c - X[i + 1]).entries())
    return out + [s * mon.trace() - 1 - lam - s * trace_integral.exp() / lam]


def precise(row, offsets, order=14, digits=100):
    word, s = data(row)
    if "offsets" in row or "params" in row or len(offsets) != 3 or order < 1:
        raise ValueError("expected a base marker, three offsets and positive order")
    with ctx.workdps(digits):
        lam = R(str(row.get("mark", -s * 0.5)))
        p = [
            R(str(v)).mid()
            for X, t in zip(row["states"], row["t"])
            for v in [*X[1:], t]
        ]
        p.append(R(str(row["beta"])).mid())
        F, J, _ = equations(p, word, lam, s, field_fn=shifted())
        if max(map(abs, F.entries())) > R("1e-10"):
            raise ValueError("unresolved base marker")
        Y = J.mid().inv().mid()
        p = [(v - u).mid() for v, u in zip(p, (Y * F).entries())]
        nodes = 2 * order + 8
        # The lower semicircle follows by conjugation.
        zs = [(C(2 * k + 1) / nodes).exp_pi_i() / 8 for k in range(nodes // 2)]
        base = [R(9), -R(8) / 7, -R(5) / 7]
        fields = [[u + z * R(str(v)) for u, v in zip(base, offsets)] for z in zs]
        u = [[C(x) for x in p] for z in zs]
        for j in range(1, order + 1):
            f = [R(0)] * len(p)
            for k, z in enumerate(zs):
                g = residual(u[k], fields[k], word, s, lam)
                f = [a + (b / z**j).real for a, b in zip(f, g)]
            v = (-Y * B(len(p), 1, f) * (R(2) / nodes)).mid().entries()
            p = [(x + y).mid() for x, y in zip(p, v)]
            u = [[x + z**j * y for x, y in zip(t, v)] for z, t in zip(zs, u)]

        def out(x):
            if not x.is_finite():
                raise ValueError("nonfinite Taylor prediction")
            return x.str(digits // 2, radius=False)

        return {
            "id": row["id"],
            "inv": s,
            "regions": row["regions"],
            "beta": out(p[-1]),
            "states": [
                [word[i // 2], out(p[3 * i]), out(p[3 * i + 1])]
                for i in range(2 * len(word))
            ],
            "t": list(map(out, p[2::3])),
            "offsets": list(offsets),
            "order": order,
            "last_term": out(max(map(abs, v))),
            "mark": str(row.get("mark", -s * 0.5)),
        }


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("input", type=argparse.FileType("r"))
    a.add_argument("id")
    a.add_argument("--direction", nargs=3, required=True)
    a.add_argument("--order", type=int, default=14)
    args = a.parse_args()
    (row,) = [r for r in json.load(args.input) if r["id"] == args.id]
    print(json.dumps([precise(row, args.direction, args.order)], indent=2))
