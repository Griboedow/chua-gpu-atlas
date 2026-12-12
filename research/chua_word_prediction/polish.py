"""Refine a numerical multiplier marker. No interval claim in this step."""

from flint import arb as R
from flint import arb_mat as Mat
from flint import ctx

I = Mat(3, 3, [1, 0, 0, 0, 1, 0, 0, 0, 1])


def tr(A):
    return sum(A[i, i] for i in range(3))


def parts(p, word, i, field_fn=None):
    side = 1 if word[i // 2] > 0 else -1
    outer = i % 2 == 0
    if field_fn is not None:
        A, eq = field_fn(p[-1], side if outer else 0)
    else:
        A = Mat(3, 3, [R(-18 if outer else 9) / 7, 9, 0, 1, -1, 1, 0, -p[-1], 0])
        eq = Mat(3, 1, [1, 0, -1]) * (R(3) * side / 2 if outer else 0)
    X = Mat(3, 1, [side, p[3 * i], p[3 * i + 1]])
    return A, eq, X, p[3 * i + 2]


def equations(p, word, lam, sign_closure, *, field_fn=None):
    n = 2 * len(word)
    m = 3 * n + 1
    J, F = Mat(m, m), Mat(m, 1)
    E, Et, Eb = [], [], []
    traces = []
    for i in range(n):
        A, eq, X, t = parts(p, word, i, field_fn)
        block = Mat(6, 6)
        for j in range(3):
            for k in range(3):
                block[j, k] = block[3 + j, 3 + k] = A[j, k]
        block[2, 4] = -1
        H = (block * t).exp()
        E.append(Mat(3, 3, [H[j, k] for j in range(3) for k in range(3)]))
        Eb.append(Mat(3, 3, [H[j, k + 3] for j in range(3) for k in range(3)]))
        Et.append(A * E[-1])
        traces.append(tr(A))
        target = (i + 1) % n
        flip = 1 if i + 1 < n else sign_closure
        Y = parts(p, word, target, field_fn)[2]
        r = eq + E[-1] * (X - eq) - Y * flip
        du, db = Et[-1] * (X - eq), Eb[-1] * (X - eq)
        for j in range(3):
            row = 3 * i + j
            F[row, 0] = r[j, 0]
            J[row, 3 * i], J[row, 3 * i + 1] = E[-1][j, 1], E[-1][j, 2]
            J[row, 3 * i + 2], J[row, m - 1] = du[j, 0], db[j, 0]
            if j:
                J[row, 3 * target + j - 1] = -flip
    # For sign s, s*M has a flow multiplier of 1 and transverse determinant s*D.
    s = sign_closure
    D = sum(p[3 * i + 2] * traces[i] for i in range(n)).exp()
    # A balanced product limits interval wrapping on long itineraries.
    # Propagate products on either side of every factor down the same tree.
    products = {}

    def product(i, j):
        mid = (i + j) // 2
        value = E[i] if j == i + 1 else product(mid, j) * product(i, mid)
        products[i, j] = value
        return value

    F[m - 1, 0] = s * tr(product(0, n)) - 1 - lam - s * D / lam

    def derivatives(i, j, tail, prefix):
        if j > i + 1:
            mid = (i + j) // 2
            derivatives(i, mid, tail * products[mid, j], prefix)
            derivatives(mid, j, tail, products[i, mid] * prefix)
            return
        J[m - 1, 3 * i + 2] = s * (tr(tail * Et[i] * prefix) - D * traces[i] / lam)
        J[m - 1, m - 1] += s * tr(tail * Eb[i] * prefix)

    derivatives(0, n, I, I)
    return F, J, D


def polish(row):
    ctx.dps = max(85, 65 + len(row["t"]))
    word = row["regions"][::2]
    s = row["inv"]
    lam = R(-s) / 2
    p = []
    for yz, t in zip(row["states"], row["t"]):
        p.extend(map(R, [*yz[1:], t]))
    p.append(R(row["beta"]))
    initial = p[:]
    for _ in range(8):
        F, J, _ = equations(p, word, lam, s)
        if all(abs(u) < R("1e-42") for u in F.entries()):
            break
        delta = J.mid().solve(F.mid())
        p = [(v - delta[i, 0]).mid() for i, v in enumerate(p)]
    else:
        raise ArithmeticError("unresolved multiplier equation")
    if max(float(abs(x - y)) for x, y in zip(p, initial)) > 1e-5:
        raise ArithmeticError("marker changed itinerary")

    def decimal(x):
        return x.str(38, radius=False)

    row["beta"] = decimal(p[-1])
    row["t"] = [decimal(u) for u in p[2::3]]
    row["states"] = [
        [x, decimal(p[3 * i]), decimal(p[3 * i + 1])]
        for i, (x, _, _) in enumerate(row["states"])
    ]
    row["period"] = decimal(sum(p[2::3]) * (2 if s == -1 else 1))
    return row
