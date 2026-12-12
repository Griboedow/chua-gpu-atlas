"""Certify a nontrivial knot by a nonconstant Fox 5-colouring of K75."""

import json
import sys
from pathlib import Path

from flint import arb, ctx, fmpz_mat, nmod_mat
from isotopy import certify_polygon
from peak_windows import expand

from validate import normalized

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))
from polygon import integer_diagram


def minor_determinant(rows):
    """Absolute determinant of a cofactor. Remove sparse unit pivots first."""
    sparse = [{j: x for j, x in enumerate(r[:-1]) if x} for r in rows[:-1]]
    cols = set(range(len(sparse)))
    while sparse:
        counts = dict.fromkeys(cols, 0)
        for row in sparse:
            for j in row:
                counts[j] += 1
        pivots = (
            (len(r) * counts[j], i, j)
            for i, r in enumerate(sparse)
            for j, a in r.items()
            if abs(a) == 1
        )
        pivot = min(pivots, default=None)
        if pivot is None:
            break
        _, i, j = pivot
        base = sparse.pop(i)
        sign = base.pop(j)
        cols.remove(j)
        # Clear the pivot column by integer row operations. Expanding along
        # that column eliminates one row and column up to an overall sign.
        for r in sparse:
            if j in r:
                multiplier = r.pop(j) * sign
                for c, x in base.items():
                    r[c] = r.get(c, 0) - multiplier * x
                    if r[c] == 0:
                        del r[c]
    if not sparse:
        return 1
    return abs(
        int(fmpz_mat([[r.get(c, 0) for c in sorted(cols)] for r in sparse]).det())
    )


def colouring(pd):
    """Collapse overpasses, fix one colour to zero and solve over F_5."""
    n = len(pd)
    assert n > 0
    labels = list(range(2 * n))

    def find(i):
        while labels[i] != i:
            i = labels[i]
        return i

    for _, b, _, d in pd:
        labels[find(b)] = find(d)
    roots = sorted({find(i) for i in range(2 * n)})
    assert len(roots) == n
    lookup = {i: j for j, i in enumerate(roots)}
    arc = [lookup[find(i)] for i in range(2 * n)]
    rows = [[0] * n for _ in range(n)]
    for row, (a, b, c, _) in zip(rows, pd):
        row[arc[a]] += 1
        row[arc[c]] += 1
        row[arc[b]] -= 2
    null, dim = nmod_mat([r[:-1] for r in rows], 5).nullspace()
    assert dim > 0, "no nonconstant colouring modulo 5"
    values = [int(null[i, 0]) for i in range(n - 1)] + [0]
    colors = [values[i] for i in arc]
    # Check every original PD relation directly, independently of the solve.
    assert len(set(colors)) > 1
    assert all(
        colors[b] == colors[d] and (colors[a] + colors[c] - 2 * colors[b]) % 5 == 0
        for a, b, c, d in pd
    )
    return "".join(map(str, colors)), minor_determinant(rows)


def check_seed(row, digits, tolerance):
    """Compare the starting vectors of contrast.py and validate.normalized."""
    coords = [v for (_, y, z), t in zip(row["states"], row["t"]) for v in (y, z, t)]
    coords.append(row["beta"])
    with ctx.workdps(digits):
        guess = [arb(v).mid() for v in coords]
    initial = [arb(str(v)).mid() for v in coords]
    assert all(abs(a - b) < arb(tolerance) for a, b in zip(guess, initial))


def verify_p75(base):
    """Identify the wide-window marker with the archived unknot polygon."""
    row = expand(json.loads((base / "chua-contrast/p75-seed.json").read_text()))
    row["id"] = "P75"
    flights = []
    m = normalized(row, witness=flights)
    assert m["peaks"] == 75 and row["inv"] == -1
    check_seed(row, 65, "1e-50")
    assert arb(m["max_error_upper"]) < arb("1e-31")
    source = base / "chua-layer-forecast/isotopy_normalized.json"
    archived = next(r for r in json.loads(source.read_text()) if r["id"] == "P75")
    assert archived["status"] == "certified" and archived["knot"] == "unknot"
    _, result = certify_polygon(row, samples=archived["samples"], witness=flights)
    assert result["sha256"] == archived["sha256"] and m["beta"] == archived["beta"]


def main():
    base = Path(__file__).resolve().parents[2] / "results"
    verify_p75(base)
    source = base / "chua-peak-search/peaks.jsonl"
    row = expand(
        next(
            r for r in map(json.loads, source.read_text().splitlines()) if r["K"] == 75
        )
    )
    flights = []
    m = normalized(row, witness=flights)
    assert m["peaks"] == 75 and row["inv"] == 1
    check_seed(row, 160, "1e-100")
    assert m["qr"] == "1e-42" and arb(m["max_error_upper"]) < arb("1.01e-42")
    vertices, result = certify_polygon(
        row, samples=512, witness=flights, physical_cones=True
    )
    link = integer_diagram(vertices, 3)
    assert len(link.link_components) == 1
    pd = link.PD_code()
    colors, determinant = colouring(pd)
    assert determinant == 475
    result.update(
        source="normalized",
        beta=m["beta"],
        peaks=m["peaks"],
        parameter_radius=m["radius"],
        qr=m["qr"],
        view=3,
        crossings=len(pd),
        modulus=5,
        determinant=determinant,
        colors=colors,
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require assertions")
    main()
