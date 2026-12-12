"""Numerical lift from a quadratic critical word to a marked Chua orbit."""

from functools import lru_cache

import numpy as np
from model import forecast
from polish import polish
from return_map import Chart, predict
from scipy.linalg import expm

# Rounded starts for three SHORT returns, independent of the target word.
# beta, then y,z at x=0 and five positive half-return flight times.
SEEDS = {
    "S08": (14.330, 0.23686, -0.44514, 1.500, 1.502, 0.602, 1.428, 0.414),
    "S11": (14.359, 0.26641, -0.39595, 0.938, 3.791, 0.774, 1.355, 0.390),
    "E05": (14.210, 0.28139, -0.35288, 0.636, 6.145, 0.780, 1.361, 0.381),
}


@lru_cache(None)
def center(chart):
    beta, *q = SEEDS[chart]
    return Chart({"beta": beta, "q": q})


def solve(word, chart, *, return_chart=None):
    forecast(word, chart)
    if len(word) < 2:
        raise ValueError("the C word is the base chart itself")
    m = center(chart) if return_chart is None else return_chart
    w = predict(m, word)
    X = w[:-1].reshape(-1, 2)
    db = w[-1] * m.scale
    b = m.b + db
    Q = m.origin + (X / m.k) @ m.T.T + np.array([0, m.fv * db])
    out, _, T = m.eval(Q, b)
    if np.max(abs(out - np.roll(Q, -1, axis=0))) > 1e-9:
        raise ValueError("Section mismatch")
    states = []
    times = []
    reg = []
    R = np.array([[-m.alpha * (1 + m.m0), m.alpha, 0], [1, -1, 1], [0, -b, 0]])
    A = R.copy()
    A[0, 0] = -m.alpha * (1 + m.m1)
    c = (m.m1 - m.m0) / (1 + m.m1) * np.array([1.0, 0.0, -1.0])
    for k, (q, t) in enumerate(zip(Q, T)):
        sign = (-1) ** k
        u = expm(R * t[0]) @ np.r_[0, q]
        for j in range(1, 5):
            u[0] = 1.0
            r = j % 2
            reg.append(r * sign)
            dt = t[j] + (T[(k + 1) % len(T), 0] if j == 4 else 0)
            states.append([sign, *(u[1:] * sign)])
            times.append(dt)
            u = expm((A if r else R) * t[j]) @ (u - r * c) + r * c
    return polish(
        {
            "id": chart + "_" + word,
            "beta": b,
            "inv": (-1) ** len(T),
            "regions": reg,
            "states": states,
            "t": times,
        }
    )
