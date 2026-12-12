"""Numerical, high-precision continuation in normalized trace on the base slice."""

import math
import sys
from pathlib import Path

import numpy as np
from flint import arb as R
from flint import arb_mat as Mat
from flint import ctx

from window import pack_root, physical, unpack

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_peak_search"))
from polish import equations
from search import blocksolve


def evaluate(p, word, sign, q):
    # Reuse the +1 system. Replace its last equation by T-q(1+D).
    F, J, d = equations(p, word, R(1), sign)
    D = d * sign
    h = len(p) - 1
    F[h, 0] += (1 - q) * (1 + D)
    for k in range(2, h, 3):
        J[h, k] += (1 - q) * D * R(-25 if (k // 3) % 2 == 0 else 2) / 7
    return F, J, D


def narrow_window(row, *, mesh=1, digits=170, roots=False):
    """Continue q=trace/(1+det) to both endpoints, retaining decimal strings.

    The normalized trace must be a regular coordinate here. Use window()
    for branches on which it turns. Validate the output independently before
    asserting a bifurcation or a connected interval of attraction.
    """
    if digits < 40 or mesh < 1 or not math.isfinite(mesh):
        raise ValueError("require digits>=40 and mesh>=1")
    D, _ = unpack(row)
    word = row["regions"][::2]
    n, sign = D.n, D.inv
    with ctx.workdps(max(digits + 70, digits + n)):
        p = []
        for (_, y, z), t in zip(row["states"], row["t"]):
            p.extend(map(R, [y, z, t]))
        p.append(R(row["beta"]))
        lam = R(-sign) / 2
        target = R(10) ** (-digits + 15)

        def fix(p, q=None):
            p = list(p)
            for _ in range(10):
                if q is None:
                    F, J, d = equations(p, word, lam, sign)
                    d *= sign
                else:
                    F, J, d = evaluate(p, word, sign, q)
                if max(abs(x) for x in F.entries()) < target:
                    break
                dx = blocksolve(J.mid(), F.mid(), n, sign)
                p = [(x - u).mid() for x, u in zip(p, dx)]
            else:
                raise ValueError("unresolved high precision closure")
            if not (abs(d) < 1):
                raise ValueError("unexpected determinant crossing")
            _, k = physical(D, np.array(list(map(float, p))))
            return p, J, d, k

        initial = p
        p, _, d, k = fix(initial)
        if max(abs(x - y) for x, y in zip(p, initial)) > R("1e-7"):
            raise ValueError("marker moved too far")
        q0 = ((lam + d / lam) / (1 + d)).mid()
        if not abs(q0) < 1:
            raise ValueError("unstable marker")
        _, J, _ = evaluate(p, word, sign, q0)

        def fmt(x):
            return x.str(digits, radius=False)

        def period(x):
            return fmt(sum(x[2::3]) * (2 if sign == -1 else 1))

        def advance(v, H, det, q, dq):
            # Tangent predictor and branch sanity checks on the full state.
            F = Mat(len(p), 1)
            F[len(p) - 1, 0] = dq * (1 + det)
            step = blocksolve(H.mid(), F.mid(), n, sign)
            pred = [(x + u).mid() for x, u in zip(v, step)]
            w, J, d, k = fix(pred, q + dq)
            if max(abs(x - y) for x, y in zip(w, pred)) > max(abs(u) for u in step) / 5:
                raise ValueError("large normal correction, refine mesh")
            return w, J, d, k

        def collapse(v, H, det, q, count, direction):
            # A +1 endpoint may be the square of a -1 parent. Then the
            # full equations become singular as the two half orbits coincide.
            m = n // 2
            s = word[0] * word[m // 2]
            if n % 4 or sign != 1 or word[m // 2 :] != [s * r for r in word[: m // 2]]:
                raise ValueError("no candidate parent")

            def halves(x):
                return x[: 3 * m], [
                    u if i % 3 == 2 else s * u for i, u in enumerate(x[3 * m : -1])
                ]

            gap = None
            for _ in range(25):
                dq = (1 - q) / 2
                w, H, det, kw = advance(v, H, det, q, dq)
                delta = direction * (w[-1] - v[-1])
                if not delta > 0:
                    raise ValueError("nonmonotone approach to parent")
                q += dq
                count += 1
                v = w
                a, b = halves(v)
                old, gap = gap, max(abs(x - y) for x, y in zip(a, b))
            if not (gap < R("1e-5") and abs(2 * (gap / old) ** 2 - 1) < R("1e-3")):
                raise ValueError("no square-root coalescence")
            z = [(x + y) / 2 for x, y in zip(a, b)] + [v[-1]]
            init = z
            parent_code = word[: m // 2]
            for _ in range(10):
                F, J, d = equations(z, parent_code, R(-1), s)
                if max(abs(x) for x in F.entries()) < target:
                    break
                dx = blocksolve(J.mid(), F.mid(), m, s)
                z = [(x - u).mid() for x, u in zip(z, dx)]
            else:
                raise ValueError("parent not resolved")
            if not (
                0 < direction * (z[-1] - v[-1]) < 2 * delta
                and d < 1
                and max(abs(x - y) for x, y in zip(z, init)) < gap / 10
            ):
                raise ValueError("distant parent")
            P, _ = unpack(
                dict(
                    row,
                    inv=s,
                    regions=row["regions"][:m],
                    states=row["states"][:m],
                    t=row["t"][:m],
                )
            )
            _, pk = physical(P, np.array(list(map(float, z))))
            if pk * (2 if s == 1 else 1) != kw:
                raise ValueError("parent peak mismatch")
            kind = "period_halving_limit" if s == 1 else "symmetry_restoration_limit"
            out = {
                "beta": fmt(z[-1]),
                "period": fmt(2 * sum(z[2::3])),
                "peaks": kw,
                "event": kind,
                "mark": 1,
                "trace": fmt(1 + d * d),
                "det": fmt(d * d),
                "steps": count,
                "gradient": None,
                "parent_peaks": pk,
            }
            if roots:
                out["parent"] = pack_root(
                    P, z, row.get("id", "cycle") + "_parent", -1, fmt
                )
            return z[-1], out

        def walk(mark):
            v, H, det = p, J, d
            count = math.ceil(abs(float(mark - q0)) * 4 * mesh)
            dq = (mark - q0) / count
            direction = None
            q = q0
            for j in range(1, count + 1):
                try:
                    w, H, det, kw = advance(v, H, det, q, dq)
                except (ArithmeticError, ValueError):
                    if (
                        mark == 1
                        and j == count
                        and direction
                        and sign == 1
                        and n % 4 == 0
                    ):
                        return collapse(v, H, det, q, j - 1, direction)
                    raise
                if direction is None:
                    direction = 1 if w[-1] > v[-1] else -1
                if not (direction * (w[-1] - v[-1]) > 0):
                    raise ValueError("nonmonotone beta")
                v = w
                q += dq
            kind = (
                "unit"
                if mark == 1
                else ("minus_unit" if sign == 1 else "half_minus_unit")
            )
            out = {
                "beta": fmt(v[-1]),
                "period": period(v),
                "peaks": kw,
                "event": kind,
                "mark": mark,
                "trace": fmt(mark * (1 + det)),
                "det": fmt(det),
                "steps": count,
                "gradient": None,
            }
            if roots:
                out["root"] = pack_root(D, v, row.get("id", "cycle"), mark, fmt)
            return v[-1], out

        (a, L), (b, U) = sorted([walk(-1), walk(1)], key=lambda pair: pair[0])
        if not (a < p[-1] and p[-1] < b):
            raise ValueError("nonbracketing events")
        width = b - a
        if not width > R(10) ** (-digits + 20):
            raise ValueError("increase digits")
        return {
            "id": row.get("id"),
            "beta": fmt(p[-1]),
            "period": period(p),
            "peaks": k,
            "gradient": None,
            "width_gradient": None,
            "width": fmt(width),
            "lower": L,
            "upper": U,
            "status": "numerical-high-precision",
        }
