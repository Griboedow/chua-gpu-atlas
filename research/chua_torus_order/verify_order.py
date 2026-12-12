"""Interval checks for same-parity orders in all long alternating passages."""

import argparse
import json
import sys
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chua_torus_saddle"))
from torus_saddle import col, samples, setup, submatrix


def coordinates():
    return mat([[b("-.664"), b("-.2")], [b("1.68"), -1]])


def rect(z):
    a, h = z.entries()
    assert b("-.072661") < a < b("-.066924")
    assert b(".840810") < h < b(".840859")


def mean_enclosure(half, beta, center, ra, rh):
    """Enclose the interval mean of DH for any segment in a chart rectangle."""
    R = coordinates()
    point = R.inv() * (center + col([b(0, ra), b(0, rh)]))
    out, J, _, arcs = half.evaluate(list(point.entries()), beta, verify_path=True)
    D = R * submatrix(J) * R.inv()
    assert D[0, 1] < 0
    # The return is signed: the denominator in the velocity ratio is
    # negative before the sign change. Both input and output x vanish.
    exponent = sum((b(-25) if a["region"] else b(2)) / 7 * a["duration"] for a in arcs)
    det = -exponent.exp() * point[0, 0] / out[0, 0]
    assert b("-.000059") < det < b("-.000050")
    # det(mean D)=mean(det D)-mean(det(D-mean D)) in dimension two.
    correction = (D - D).det()
    assert abs(correction) < b("4e-6")
    mean_det = det - correction
    assert b("-.000064") < mean_det < b("-.000045")
    return (
        D,
        mean_det,
        {
            "matrix": [[D[i, j].str(12) for j in range(2)] for i in range(2)],
            "determinant": det.str(12),
            "correction": correction.str(12),
            "mean_determinant": mean_det.str(12),
        },
    )


def recurrence(D, det, E, sign):
    """If the *next* source point has even parity, sign=+1."""
    ratio = E[0, 1] / D[0, 1]
    A = sign * (E[0, 0] + ratio * D[1, 1])
    B = -ratio * det
    assert A > b(".6") and 0 < B < b(".0002")
    return {"A": A.str(12), "B": B.str(12)}


def verify(digits):
    flow, beta, p, points = samples(digits)
    assert b("14.307912") < beta < b("14.307922")
    R = coordinates()
    H = flow.half
    pH = H.evaluate(list(p.entries()), beta)[0]
    centers = [R * p, R * pH]
    # The first rectangle covers all initial points of local P steps.
    # The second also contains the intermediate hit preceding the first.
    D, d, even = mean_enclosure(H, beta, centers[0], "1.6e-8", "3e-10")
    E, e, odd = mean_enclosure(H, beta, centers[1], "7e-8", "4.5e-7")
    # Start on an excursion with |u|<5.147e-8 and follow local backwards.
    # At local entry |s|<1.1e-11 and subsequently |s|<7e-11.
    assert (b(".00047") + b(".00027")) * b("7e-8") < b("7e-11")
    assert (b("5.147e-8") + b(".00025") * b("7e-11")) / b("1.7247") < b("3e-8")
    _, V, a, _ = setup(digits)
    assert abs(b(a, "1.8e-17")) < b("5.147e-8")
    local_even = R * V * col([b(0, "3e-8"), b(0, "7e-11")])
    assert abs(local_even[0, 0]) < b("1.6e-8") and abs(local_even[1, 0]) < b("3e-10")
    local_odd = D * local_even
    assert abs(local_odd[0, 0]) < b("1.1e-8") and abs(local_odd[1, 0]) < b("3e-10")
    limits = [local_even[0, 0], local_odd[0, 0]]
    tail = limits.copy()
    for center, shift in zip(centers, [local_even, local_odd], strict=True):
        rect(center + shift)
    # Position 19 is the C label, 20 and 21 give the next two P steps.
    assert len(points) == 23
    data = []
    for i, point in enumerate(points[1:]):
        h = H.evaluate(list(point.entries()), beta)[0]
        pair = R * point, R * h
        for z in pair:
            rect(z)
        offsets = [(z - center)[0, 0] for z, center in zip(pair, centers, strict=True)]
        if i < 19:
            for j, x in enumerate(offsets):
                assert (-1) ** i * x > limits[j].abs_upper()
                limits[j] = abs(x)
                tail[j] = tail[j].union(x)
        elif i == 19:
            ce, co = offsets
            assert ce < tail[0] and co < tail[1]
        elif i == 20:
            de, do = offsets
            assert de > tail[0] and do > tail[1]
        else:
            fe, fo = offsets
            assert fe < ce and co < fo < do
            assert b("-7e-8") < fo < b("-6e-8")
            assert abs((pair[1] - centers[1])[1, 0]) < b("4.5e-7")
        data.append([x.str(14) for x in offsets])
    return {
        "even": even,
        "odd": odd,
        "even_to_odd_to_even": recurrence(D, d, E, -1),
        "odd_to_even_to_odd": recurrence(E, e, D, 1),
        "centers": [[x.str(14) for x in z.entries()] for z in centers],
        "local_deviations": [
            [x.str(14) for x in z.entries()] for z in (local_even, local_odd)
        ],
        "excursion_a_deviations": data,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digits", type=int, default=100)
    args = p.parse_args()
    print(json.dumps(verify(args.digits), indent=2))
