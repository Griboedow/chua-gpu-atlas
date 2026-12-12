"""Global separatrix loop and homoclinic saddle linking certificates."""

import argparse
import json
from pathlib import Path

from chain import extrema, samples
from escape import axes, boxes, check, prop
from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

RESULTS = Path(__file__).resolve().parents[2] / "results"
SCALE = 10**14


def polygon(segments):
    pieces = []
    for A, X, dt, n in segments:
        h = dt / n
        unit = (A * h * b("0.5", "0.5")).exp()
        # Enclose each vertex separately to avoid accumulated wrapping.
        for i in range(n):
            point = (A * (h * i)).exp() * X
            hull = (unit * point).entries()[:3]
            v = [round(float(t.mid()) * SCALE) for t in point.entries()[:3]]
            pieces.append((v, hull))
    return pieces


def finalize(pieces):
    result = []
    for i, (p, U) in enumerate(pieces):
        q = pieces[(i + 1) % len(pieces)][0]
        bounds = [x.union(b(w) / SCALE).union(b(v) / SCALE) for x, w, v in zip(U, p, q)]
        result.append((p, [t - r for t, r in zip(q, p)], bounds))
    return result


def disjoint_link(first, second):
    count = 0
    events = []
    for i, (p, d, U) in enumerate(first):
        for j, (q, e, V) in enumerate(second):
            assert any(not x.overlaps(y) for x, y in zip(U, V)), (i, j, U, V)
            if any(not x.overlaps(y) for x, y in zip(U[:2], V[:2])):
                continue
            x, y, z = [a - bb for a, bb in zip(q, p)]
            den = d[0] * e[1] - e[0] * d[1]
            A = x * e[1] - e[0] * y
            B = x * d[1] - d[0] * y
            if den < 0:
                den, A, B = -den, -A, -B
                sg = -1
            else:
                sg = 1
            if not (0 <= A <= den and 0 <= B <= den):
                continue
            assert 0 < A < den and 0 < B < den, ("non-generic projection", i, j)
            C = z * den + B * e[2] - A * d[2]
            assert C
            sign = sg * (1 if C < 0 else -1)
            events.append([i, j, sign])
            count += sign
    assert count % 2 == 0
    return count // 2, events


def saddle(rate=85, digits=100, *, witness=None):
    f, beta, pB, points = samples(digits)
    a, h, k = b(9), -b(9) / 7, b(18) / 7

    def generator(outer):
        return mat(
            [
                [-k if outer else -h, a, 0, (k - h if outer else 0)],
                [1, -1, 1, 0],
                [0, -beta, 0, 0],
                [0, 0, 0, 0],
            ]
        )

    def half(p):
        _, _, _, arcs = f.evaluate(list(p.entries()), beta, verify_path=True)
        segments = []
        ns = []
        assert len(arcs) == 5
        for i, arc in enumerate(arcs):
            assert arc["region"] == i % 2
            T = arc["duration"]
            X = mat([[x] for x in arc["start"].entries()] + [[1]])
            A = generator(i % 2)
            n = rate * [155, 155, 61, 144, 42][i] // 100 + 1
            ns.append(extrema(A, X, T, n))
            segments.append((A, X, T, n))
        assert ns == [2, 1, 1, 1, 0], ns
        return polygon(segments)

    s = half(pB)
    for p in points:
        e = half(p)
        for (_, U), (_, V) in zip(s, e):
            U[:] = [x.union(y) for x, y in zip(U, V)]
    full = finalize(s + [([-t for t in p], [-x for x in U]) for p, U in s])
    _R, _ell, _rho, seed, tip = axes(a, beta, h, k)
    C, _, _, _, enc, _, basis, _, derivative, *_ = prop(a, beta, h, k)
    for i in range(800):
        T = b(i).union(b(i + 1)) / 500
        z = enc(C, T)
        assert z > -1 and (z < 1 or derivative(C, basis(T)) < 0)
    X = mat([[t] for t in seed] + [[1]])
    A = -generator(False)
    arc = polygon([(A, X, b(8) / 5, 8 * rate // 5)])
    endpoint = ((A * (b(8) / 5)).exp() * X).entries()[:3]
    for p, q in [(endpoint, tip), (tip, seed)]:
        for i in range(rate):
            U = [x + (y - x) * b(i).union(b(i + 1)) / rate for x, y in zip(p, q)]
            V = [x + (y - x) * i / rate for x, y in zip(p, q)]
            arc.append(([round(float(t.mid()) * SCALE) for t in V], U))
    loop = finalize(arc)
    n, events = disjoint_link(full, loop)
    assert n == 2
    if witness is not None:
        witness(full, loop)
    return {
        "saddle_edges": len(full),
        "loop_edges": len(loop),
        "link": n,
        "mixed_crossings": events,
        "half_return_boxes": len(points),
        "extrema": [2, 1, 1, 1, 0],
    }


def constants():
    hom = RESULTS / "chua-layer-infinity"
    conf = json.loads((hom / "connection-center.json").read_text())
    source = json.loads((hom / "tangency-certificate-100.json").read_text())
    assert all(source["gates"].values())
    m = b("1.64689")
    M = b(1504)
    X = abs(b(b(conf["a"]), b("1e-14")))
    c = b("0.00024")
    d = b("0.00032")
    b0 = b("0.00035")
    L = b(".001")
    assert b("1.6469") - L * b0 > m and b("1.6469") - L * c > m
    assert 1500 * (1 + L) ** 2 + 2000 * b0 < M
    assert 1500 * (1 + L) ** 2 + 2000 * (d + c * L) * c < M
    assert d + c * L < b("0.000321")
    eps = M * X / (2 * m * (m - 1))
    eta = M * b("1e-7") / (m * (1 - b("0.000321")))

    def bound(z):
        assert z < 1
        return (1 - z).union(1 / (1 - z))

    def certified(data, lo, hi):
        assert b(data["lower"]) > b(lo) and b(data["upper"]) < b(hi)
        return b(lo).union(b(hi))

    G = certified(source["parameter_unfolding"], "3.3728", "3.3731")
    T = certified(source["normal_curvature"], "2.0956e13", "2.1447e13")
    unstable = certified(
        source["full_return_multipliers"][0], "2.7134317828", "2.7134317831"
    )
    D = X * bound(L * L + eta + eps) / G
    C = 2 * bound(L * L + eta + 2 * eps) ** 2 / (G * T)
    Q = 2 * G * bound(eps) ** 2 / (T * X * X)
    assert D > b("2.210e-8") and D < b("2.212e-8")
    assert C > b("2.763e-14") and C < b("2.831e-14")
    assert Q > b("56.53") and Q < b("57.88")
    assert 1 / unstable**2 > b(".1358195179") and 1 / unstable**2 < b(".1358195180")
    return {
        "abs_D": ["2.210e-8", "2.212e-8"],
        "C": ["2.763e-14", "2.831e-14"],
        "Q": ["56.53", "57.88"],
        "parity_ratio": ["0.1358195179", "0.1358195180"],
    }


def escape_proof(digits):
    ctx.dps = digits
    n = (2, 30, 4, 2)
    total = 0
    for p in boxes(n):
        ok, r = check(*p)
        assert ok, (p, r)
        assert r[0] > b(".058") and r[1] > b(".025")
        total += 1
    assert total == 480
    return {
        "boxes": total,
        "splits": list(n),
        "slab_margin_lower": "0.058",
        "plane_margin_lower": "0.025",
        "separating_normal": ["1", "0.715", "0.53"],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digits", type=int, default=100)
    p.add_argument("--rate", type=int, default=85)
    args = p.parse_args()
    if args.digits < 80 or args.rate < 60:
        p.error("Use at least 80 digits and a grid rate of at least 60")
    ctx.dps = args.digits
    result = {
        "digits": args.digits,
        "rate": args.rate,
        "constants": constants(),
        "box": escape_proof(args.digits),
        "chain": saddle(args.rate, args.digits),
    }
    print(json.dumps(result, indent=2))
