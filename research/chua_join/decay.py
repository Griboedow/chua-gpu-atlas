"""Asymptotic deficit of the dominant full-period transverse multiplier."""


def decay(chart, solution, mark):
    """Use a certified neutral point in a regular signed duration chart."""
    assert chart.s in (-1, 1) and mark in (-1, 1)
    n = chart.n
    t = solution[chart.k]
    _, j, _ = chart.modal(solution, t)
    # The control enters only the last equation, as -T.
    v = j.solve(chart.unit)
    f, a, unsigned_det = chart.endpoint(solution, mark)
    assert f[n, 0].contains(0) and 0 < unsigned_det < 1
    # The last residual is -mark times the corresponding Schur margin.
    margin = -mark * (a * v)[n, 0]
    assert abs(margin) > 0
    factor = 2 if chart.s == -1 else 1
    coefficient = factor * abs(margin) / (1 - chart.s * unsigned_det)
    if mark == -1:
        derivative = v[n, 0]
        assert abs(derivative) > 0
        coefficient /= abs(derivative)
    else:
        # beta_T is exactly zero at the fold. The missing beta column of
        # the matrix derivative is multiplied by this zero.
        assert v[n, 0].contains(0)
        _, _, change = chart.modal(solution, t, w=v.entries())
        derivative = -j.solve(change * v)[n, 0]
        assert derivative < 0
        coefficient *= (-2 / derivative).sqrt()
    assert coefficient.is_finite() and coefficient > 0
    return {
        "margin_derivative": margin.str(20),
        "beta_derivative_order": 1 if mark == -1 else 2,
        "beta_derivative": derivative.str(20),
        "coefficient": coefficient.str(20),
        "exponent": 1 if mark == -1 else 0.5,
    }
