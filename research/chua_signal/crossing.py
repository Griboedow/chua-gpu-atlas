"""Exact inversion from one-sided voltage derivatives at a switch.

Pass derivative values, not Taylor coefficients. This reference calculation
is for exact inputs. Use identify.py for sampled traces.
"""

from fractions import Fraction


def _solve(rows):
    for col in range(6):
        pivot = next((i for i in range(col, 6) if rows[i][col]), None)
        if pivot is None:
            raise ValueError("Singular switch equations")
        rows[col], rows[pivot] = rows[pivot], rows[col]
        rows[col] = [v / rows[col][col] for v in rows[col]]
        for i in range(6):
            if i == col:
                continue
            rows[i] = [v - rows[i][col] * z for v, z in zip(rows[i], rows[col])]
    return [row[-1] for row in rows]


def _solve_switch(left, right):
    if len(left) < 4 or len(right) < 4 or abs(left[0]) != 1 or left[:2] != right[:2]:
        raise ValueError("Expected continuous x and x derivative at a diode threshold")
    m = 1 if left[1] else 3
    if m == 3 and (left[2] or not left[3] or left[:4] != right[:4]):
        raise ValueError("No crossing")
    if min(len(left), len(right)) < m + 7:
        raise ValueError(f"Provide derivatives up to order {m + 6}")
    # u is x on one side of the event and constant on the other.
    outward = left[0] * left[m] > 0
    dx = [y - x for x, y in zip(left, right)]
    du = (
        [Fraction(0)] + [-q for q in left[1:]] if outward else [Fraction(0)] + right[1:]
    )

    def jump(seq, j):
        return seq[j] if j >= 0 else Fraction(0)

    rows = [
        [jump(seq, j - k) for seq in (dx, du) for k in range(3)] + [-dx[j + 1]]
        for j in range(m, m + 6)
    ]
    A, B, C, b, bc, bd = _solve(rows)
    if not b:
        raise ValueError("No slope change")
    c, d = bc / b, bd / b
    a = A - c
    # Time calibration dt/dtau is allowed to be unknown.
    gain = d + a * c - B
    if gain <= 0:
        raise ValueError("Nonpositive scaled alpha")
    rate = c - (a * d - C) / gain
    if rate <= 0:
        raise ValueError("Nonpositive clock rate")
    alpha = gain / rate**2
    gamma = c / rate - 1
    beta = d / rate**2 - gamma
    if beta <= 0 or gamma < 0:
        raise ValueError("Incompatible coefficients")
    a, b = a / rate, b / rate
    return alpha, beta, gamma, a, b, rate, outward


def invert(left, right):
    """Return exact alpha, beta, gamma, m0, m1, y, z and dt/dtau at a crossing.

    left[k] and right[k] are the kth derivatives of x at the left and
    right limits. Use rationals for this rational-arithmetic implementation.
    """
    left, right = ([Fraction(x) for x in side] for side in (left, right))
    alpha, beta, gamma, a, b, rate, outward = _solve_switch(left, right)
    left, right = ([v / rate**k for k, v in enumerate(side)] for side in (left, right))
    m0, m1 = (a + b) / alpha - 1, a / alpha - 1
    y = (left[1] + (a + b) * left[0]) / alpha
    z = (left[2] + (a + b if outward else a) * left[1]) / alpha - left[0] + y
    # Reject incompatible derivative lists even if their jumps agree.
    for values, inner in ((left, outward), (right, not outward)):
        u, v, w = left[0], y, z
        for j in range(1, len(values)):
            clip = u if inner or j == 1 else 0
            u, v, w = alpha * v - a * u - b * clip, u - v + w, -beta * v - gamma * w
            if u != values[j]:
                raise ValueError("Incompatible voltage derivatives")
    return alpha, beta, gamma, m0, m1, y, z, rate


def invert_voltage(left, right, side):
    """Fit exact instrument derivatives of V = offset + gain*x, gain > 0.

    side is the proposed threshold in model coordinates, either 1 or -1.
    Try both for an unlabeled crossing. Check consistency with the entire
    observed range separately. Returns alpha, beta, gamma, m0, m1, clock,
    offset and gain. Two final None entries denote a free positive gain
    with offset = V_at_switch - side * gain.
    """
    left, right = ([Fraction(v) for v in seq] for seq in (left, right))
    if side not in (-1, 1) or not left or not right or left[0] != right[0]:
        raise ValueError("Provide a threshold sign and continuous voltage")
    threshold = left[0]
    # The constant term cancels, and both jump series scale by the gain.
    left[0] = right[0] = Fraction(side)
    alpha, beta, gamma, a, b, rate, outward = _solve_switch(left, right)
    middle = left if outward else right
    d1, d2, d3 = (middle[i] / rate**i for i in range(1, 4))
    h, c, d = a + b, 1 + gamma, beta + gamma
    constant = h * d - alpha * gamma
    numerator = -(d3 + (h + c) * d2 + (d + h * c - alpha) * d1)
    if constant:
        gain = side * numerator / constant
        if gain <= 0:
            raise ValueError("The chosen threshold requires nonpositive gain")
        offset = threshold - side * gain
    elif numerator:
        raise ValueError("Incompatible derivatives in the middle region")
    else:
        offset = gain = None

    # A representative gain of one suffices in the free-gain case.
    for seq in (left, right):
        seq[1:] = [v / (gain or 1) for v in seq[1:]]
    alpha, beta, gamma, m0, m1, _, _, rate = invert(left, right)
    return alpha, beta, gamma, m0, m1, rate, offset, gain
