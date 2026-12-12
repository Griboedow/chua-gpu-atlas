"""Classify the local branches at the signed minus-unit endpoints of P75 and K75."""

import argparse
import json
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from contrast import enclose_at, frechet, projected, proof_cell, refine, vector
from peak_windows import expand
from validate import data, parts


def coefficient(z, word, s):
    """d beta/d(amplitude squared), with the last flight time as amplitude."""
    n = 2 * len(word)
    m = 3 * n
    _, J, D = projected(z, word, s, b(-1))
    assert abs(D) < 1
    A = mat(m, m, [J[i, j] for i in range(m) for j in range(m)])
    # Reverse the signed seam for alternating variations. The bordered
    # matrix fixes the last time component and removes the left nullity.
    B = mat(m + 1, m + 1)
    for i in range(m):
        for j in range(m):
            B[i, j] = A[i, j]
    for i in range(2):
        B[m - 2 + i, i] = s
    B[0, m] = B[m, m - 1] = 1
    unit = vector([0] * m + [1])
    v = B.solve(unit).entries()
    left = B.transpose().solve(unit).entries()
    assert v[-1].contains(0) and left[-1].contains(0)
    Db = mat(3, 3)
    Db[2, 1] = -1
    jets = []
    rhs = mat(m, 2)
    for i in range(n):
        k = 3 * i
        F, c, U, t = parts(z, word, i)
        E, Eb = frechet(F, t)
        r = v[k + 2]
        w = vector([0, v[k], v[k + 1]])
        f = U - c
        L = F * r
        Y = E * f
        V = E * w
        p1 = V + L * Y
        p2 = L * (V + (L * Y) / 2)
        p3 = L * L * (V / 2 + (L * Y) / 6)
        db = Eb * (w + L * f) + (E * Db * f) * r
        jets.append((L * E, F * p1, db, p3))
        for j in range(3):
            rhs[k + j, 0] = -J[k + j, m]
            rhs[k + j, 1] = -p2[j, 0]
    # The mean solution varies with beta and squared amplitude.
    R = A.solve(rhs)
    trans = J[m, m] + sum(J[m, i] * R[i, 0] for i in range(m))
    assert not trans.contains(0)
    g = []
    for col in range(2):
        value = b(0)
        for i, (Y, T, db, p3) in enumerate(jets):
            k = 3 * i
            change = (
                Y * vector([0, R[k, col], R[k + 1, col]])
                + T * R[k + 2, col]
                + (db, p3)[col]
            )
            value += sum(left[k + j] * change[j, 0] for j in range(3))
        assert not value.contains(0)
        g.append(value)
    slope = -g[1] / g[0]
    assert not slope.contains(0)
    return slope, trans


def verify(row, m, digits):
    word, s = data(row)
    with ctx.workdps(digits):
        guess = [
            b(v).mid()
            for (_, y, z), t in zip(row["states"], row["t"])
            for v in (y, z, t)
        ]
        guess.append(b(row["beta"]).mid())
        h = b(1) / m
        p, _, C, r, rho, _, _, audit = proof_cell(guess, word, s, b(1 - m) / m, h)
        u = refine(p, word, s, b(-1))
        z = enclose_at(u, b(-1), C, r, p, rho, word, s)
        slope, trans = coefficient(z, word, s)
        assert audit["peaks"] == 75
        return {
            "closure": s,
            "beta": z[-1].str(digits // 2),
            "minus_unit_margin_beta_derivative": trans.str(20),
            "beta_derivative_in_squared_amplitude": slope.str(20),
            "criticality": "supercritical" if slope * trans < 0 else "subcritical",
            "event": "period doubling" if s == 1 else "symmetry breaking",
        }


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    base = Path(__file__).resolve().parents[2] / "results"
    wide = expand(json.loads((base / "chua-contrast/p75-seed.json").read_text()))
    narrow = expand(
        next(
            x
            for x in map(
                json.loads,
                (base / "chua-peak-search/peaks.jsonl").read_text().splitlines(),
            )
            if x["K"] == 75
        )
    )
    results = {"P75": verify(wide, 5, 65), "K75": verify(narrow, 1, 160)}
    text = json.dumps(results, indent=2, allow_nan=False) + "\n"
    if opt.out:
        opt.out.write_text(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
