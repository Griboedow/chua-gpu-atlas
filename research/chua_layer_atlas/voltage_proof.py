"""Interval verification of a rank word and its simple-strip hypothesis."""

import argparse
import json
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cached_property, partial
from itertools import combinations
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat

from voltage import encode, predict_pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_word_prediction"))

from enclose import propagate


def landmarks(A, c, initial, T, levels):
    """Enclose all internal extrema and all specified level crossings."""
    stack = [(b(0), b(1), 0)]
    roots = []
    while stack:
        l, h, k = stack.pop()
        assert k < 40, "unresolved voltage landmark"
        time = l.union(h) * T
        p = propagate(A, initial, time)
        v = A * p
        candidates = ([None] if v[0, 0].contains(0) else []) + [
            a for a in levels if (p[0, 0] + c[0, 0]).contains(a)
        ]
        if not candidates:
            continue
        if len(candidates) == 1:
            a = candidates[0]
            Q = A if a is None else None

            def values(t, Q=Q, a=a):
                w = propagate(A, initial, t)
                if Q is not None:
                    w = Q * w
                return w[0, 0] + (0 if a is None else c[0, 0] - a), (A * w)[0, 0]

            derivative = (A * v if Q is not None else v)[0, 0]
            if not derivative.contains(0):
                product = values(l * T)[0] * values(h * T)[0]
                if product > 0:
                    continue
                if product < 0:
                    for _ in range(18):
                        mid = time.mid()
                        d = values(time)[1]
                        assert not d.contains(0)
                        time = time.intersection(mid - values(mid)[0] / d)
                        if time.rad() < b("1e-27"):
                            break
                    roots.append((time, a))
                    continue
        m = (l + h) / 2
        stack.extend([(m, h, k + 1), (l, m, k + 1)])
    return roots


class Cell:
    def __init__(self, field, lo, hi):
        self.field = field
        self.lo = lo
        self.hi = hi

    @cached_property
    def start(self):
        A, _c, initial = self.field
        return propagate(A, initial, self.lo)

    @cached_property
    def box(self):
        A, c, initial = self.field
        p = propagate(A, initial, self.lo.union(self.hi))
        return p[0, 0] + c[0, 0], (A * p)[0, 0], p[2, 0] + c[2, 0]

    @cached_property
    def halves(self):
        m = (self.lo + self.hi) / 2
        return Cell(self.field, self.lo, m), Cell(self.field, m, self.hi)


def check_pair(u, w):
    """Rule out any zero of H with the same derivative sign as initial H."""
    x0, v0, a = u
    x1, v1, d = w
    if x0 < x1:
        sign = 1  # At the later birth, v1 = 0.
    elif x1 < x0:
        sign = -1
    else:
        assert x0 == x1 and (v0 < v1 or v1 < v0)
        sign = 1 if v0 > v1 else -1
    A = a.field[0]
    diff = a.start - d.start
    count = 0
    stack = [(a, d, 0)]
    while stack:
        s, t, k = stack.pop()
        count += 1
        x, v, z = s.box
        y, r, q = t.box
        if not x.overlaps(y) or not v.overlaps(r) or sign * (z - q) < 0:
            continue
        if k >= 8:
            # At equal elapsed times the difference solves the homogeneous
            # ODE exactly. Compare a possible crossing to that common clock.
            tau = s.lo.union(s.hi) - a.lo
            elapsed = t.lo.union(t.hi) - d.lo
            delta = propagate(A, diff, tau)
            speed = A * propagate(A, d.start, tau.union(elapsed))
            dv = (A * delta)[0, 0]
            acc = (A * speed)[0, 0]
            if not (delta[0, 0] * acc - dv * speed[0, 0]).contains(0):
                continue
            shift = elapsed - tau
            for value, derivative in [(delta[0, 0], speed[0, 0]), (dv, acc)]:
                if not derivative.contains(0):
                    bound = value / derivative
                    if not shift.overlaps(bound):
                        shift = None
                        break
                    shift = shift.intersection(bound)
            if shift is None or sign * (delta[2, 0] - shift * speed[2, 0]) < 0:
                continue
        if k >= 54:
            raise ValueError(f"subdivide near voltage {float(x)}")
        if k % 2:
            stack.extend((s, h, k + 1) for h in t.halves)
        else:
            stack.extend((h, t, k + 1) for h in s.halves)
    return count


def verify_voltage(row, *, extra=(), marked=False):
    """Check a primitive orbit, its ordinal data and all strips."""
    from validate import normalized, patch

    flights = []
    offsets = row.get("offsets", (0, 0, 0))
    if marked:
        proof = normalized(row, offsets, witness=flights)
        result = verify_witness(flights, row["inv"] == -1, proof["peaks"], extra=extra)
        result.update(beta=proof["beta"], parameter_radius=proof["radius"])
    else:
        proof = patch(row, offsets, witness=flights)
        result = verify_witness(
            flights,
            row["inv"] == -1,
            proof["full_period_x_maxima"],
            extra=extra,
            turns=proof["voltage_extrema_per_flight"],
        )
        result.update(
            beta=proof["beta"],
            parameter_radius=proof["parameter_radius"],
            beta_radius=proof["beta_radius"],
        )
    if "offsets" in row:
        result.update(offsets=list(offsets))
    return result


def verify_witness(flights, symmetric, peaks, *, extra=(), turns=None):
    """Use enclosed Chua flights from enclose.certify or validate.normalized."""
    assert type(symmetric) is bool and peaks > 0
    sections = {a: [] for a in sorted({-1, 0, 1, *extra})}
    extrema = []
    groups = defaultdict(list)

    for mirror in [1, -1] if symmetric else [1]:
        for i, (A, c, q, start, end, T, r, _) in enumerate(flights):
            assert A[0, 1] > 0, "positive alpha required"
            c = c * mirror
            start *= mirror
            end *= mirror
            initial = mat([[start], [mirror * q[0]], [mirror * q[1]]]) - c
            levels = [a for a in sections if (a * mirror * r > 1 if r else -1 < a < 1)]
            roots = landmarks(A, c, initial, T, levels)
            if turns is not None:
                assert sum(a is None for _, a in roots) == turns[i]
            previous = None
            for t, level in [(b(0), start), *roots, (T, end)]:
                p = propagate(A, initial, t)
                x = p[0, 0] + c[0, 0] if level is None else b(level)
                speed = b(0) if level is None else abs((A * p)[0, 0])
                if previous is not None:
                    u, y, w = previous
                    assert u < t and (x < y or y < x)
                    low, vlow, high = (x, speed, y) if x < y else (y, w, x)
                    mid = (low + high) / 2
                    assert all(mid < a or a < mid for a in sections)
                    group = (sum(a < mid for a in sections), x > y)
                    groups[group].append((low, vlow, Cell((A, c, initial), u, t)))
                if level is None:
                    extrema.append(x)
                elif t < T:
                    sections[level].append((len(extrema) - 1, speed))
                previous = t, x, speed
    n = len(extrema)
    assert n == 2 * peaks
    word = encode(
        extrema, {a: [(i % n, v) for i, v in group] for a, group in sections.items()}
    )
    pairs = cells = 0
    for group in groups.values():
        for u, w in combinations(group, 2):
            cells += check_pair(u, w)
            pairs += 1
    return {
        "word": word,
        "levels": list(sections),
        "pairs": pairs,
        "boxes": cells,
    }


def run(row, *, extra, names, marked):
    result = verify_voltage(row, extra=extra, marked=marked)
    pd = predict_pd(result["word"])
    result["crossings"] = len(pd)
    if names:
        from knots import analyze
        from spherogram import Link

        try:
            result["knot"] = analyze(Link(pd))["knot"]
        except ValueError as ex:
            if str(ex) != "diagram simplification budget":
                raise
            result["knot"] = "unresolved"
    return dict(id=row.get("id"), **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("ids", nargs="*")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--cut", type=float, action="append", default=[])
    parser.add_argument("--names", action="store_true")
    parser.add_argument(
        "--marked",
        action="store_true",
        help="verify the exact marker instead of a fixed beta",
    )
    args = parser.parse_args()
    rows = json.loads(args.file.read_text())
    if isinstance(rows, dict):
        rows = rows.get("results", [rows])
    rows = [r.get("root", r) for r in rows]
    if args.ids:
        rows = [r for r in rows if r.get("id") in args.ids]
        if {r["id"] for r in rows} != set(args.ids):
            parser.error("unknown ID")
    worker = partial(
        run,
        extra=args.cut,
        names=args.names,
        marked=args.marked,
    )
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        for record in executor.map(worker, rows):
            print(json.dumps(record, separators=(",", ":")), flush=True)
