"""Interval certificate of a nondegenerate fold in the marker constraint.

Parametrize by beta, enclose the graph of all remaining variables by a
uniform Krawczyk test and prove that the path fraction has a strict maximum.
"""

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

from validate import certify_path, data, equations, identity, norm, parts


def field(a, direction):
    da, dm, dn = direction
    alpha, m, n = 9 + a * da, -b(8) / 7 + a * dm, -b(5) / 7 + a * dn

    def point(beta, r):
        c = r * (n - m) / (1 + n)
        return mat(
            [[-alpha * (1 + (n if r else m)), alpha, 0], [1, -1, 1], [0, -beta, 0]]
        ), mat([[c], [0], [-c]])

    return point


def jet(y, beta, v, db, word, s, lam, direction):
    """First and second Taylor coefficients of G along the line (v, db)."""
    a, da = y[-1], v[-1]
    alpha = 9 + a * direction[0]
    m0 = -b(8) / 7 + a * direction[1]
    m1 = -b(5) / 7 + a * direction[2]
    dal, dm, dn = [u * da for u in direction]
    p = y[:-1] + [beta]
    point = field(a, direction)
    n = 2 * len(word)
    g1, g2 = mat(len(y), 1), mat(len(y), 1)
    product = identity(9)
    L = [b(0)] * 3
    for i in range(n):
        k = 3 * i
        r = word[i // 2] if i % 2 == 0 else 0
        A, c, X, t = parts(p, word, i, point)
        m, d = (m1, dn) if r else (m0, dm)
        A1 = mat([[-dal * (1 + m) - alpha * d, dal, 0], [0, 0, 0], [0, -db, 0]])
        A2 = mat([[-dal * d, 0, 0], [0, 0, 0], [0, 0, 0]])
        c1 = (r * (dn - dm) - c[0, 0] * dn) / (1 + m1)
        C1 = mat([[c1], [0], [-c1]])
        C2 = C1 * (-dn / (1 + m1))
        dt = v[k + 2]
        coeff = [A * t, A1 * t + A * dt, A2 * t + A1 * dt]
        block = mat(9, 9)
        for h, Q in enumerate(coeff):
            L[h] += Q.trace()
            for u in range(3 - h):
                for j in range(3):
                    for l in range(3):
                        block[3 * u + j, 3 * (u + h) + l] = Q[j, l]
        # Block diagonals of exp(block) encode E0, E1, E2.
        E = block.exp()
        product = E * product
        U = mat(
            9,
            1,
            (-C2).entries()
            + (mat([[0], [v[k]], [v[k + 1]]]) - C1).entries()
            + (X - c).entries(),
        )
        W = E * U
        nxt = 3 * ((i + 1) % n)
        flip = s if i + 1 == n else 1
        for j in range(3):
            g1[k + j, 0] = W[3 + j, 0] + C1[j, 0] - (flip * v[nxt + j - 1] if j else 0)
            g2[k + j, 0] = W[j, 0] + C2[j, 0]
    D = L[0].exp()
    g1[len(y) - 1, 0] = s * (sum(product[i, i + 3] for i in range(3)) - D * L[1] / lam)
    g2[len(y) - 1, 0] = s * (
        sum(product[i, i + 6] for i in range(3)) - D * (L[2] + L[1] ** 2 / 2) / lam
    )
    return g1, g2


def model(y, beta, word, s, lam, direction):
    p = y[:-1] + [beta]
    F, J, D = equations(p, word, lam, s, field_fn=field(y[-1], direction))
    ga, _ = jet(y, beta, [b(0)] * (len(y) - 1) + [b(1)], b(0), word, s, lam, direction)
    gb = mat(len(y), 1)
    for i in range(len(y)):
        gb[i, 0], J[i, len(y) - 1] = J[i, len(y) - 1], ga[i, 0]
    return F, J, gb, D


def verify_flights(y, beta, word, s, direction):
    """Check transversality, first hits, primitivity and count extrema."""
    p = y[:-1] + [beta]
    point = field(y[-1], direction)
    n = 2 * len(word)
    hits = []
    turns = 0
    for i in range(n):
        A, c, U, t = parts(p, word, i, point)
        _, _, V, _ = parts(p, word, (i + 1) % n, point)
        flip = s if i + 1 == n else 1
        r = word[i // 2] if i % 2 == 0 else 0
        start = word[i // 2]
        stop = word[((i + 1) % n) // 2] * flip
        assert t > 0
        assert (1 if r else -1) * start * (A * (U - c))[0, 0] > 0
        assert (-1 if r else 1) * stop * (A * (V * flip - c))[0, 0] > 0
        _, k, _ = certify_path(A, c, U - c, t, r, start, stop)
        turns += k
        if r:
            hits.append((r, U[1, 0], U[2, 0]))
    hits += [(-r, -u, -v) for r, u, v in hits]
    for i, (r, u, v) in enumerate(hits):
        for t, w, z in hits[i + 1 :]:
            assert r != t or not u.overlaps(w) or not v.overlaps(z)
    factor = 2 if s == -1 else 1
    assert (factor * turns) % 2 == 0
    return factor * turns // 2


def certify_fold(row, z, shift):
    """z contains flight triples, beta, then the numerical path fraction."""
    if not __debug__:
        raise RuntimeError("interval verification requires assertions")
    word, s = data(row)
    with ctx.workdps(135):
        lam = b(-s) / 2
        direction = [b(str(v)) for v in shift]
        args = word, s, lam, direction
        y = [b(float(u)) for u in list(z[:-2]) + [z[-1]]]
        beta = b(float(z[-2]))
        assert len(y) == 6 * len(word) + 1

        def refine(y, beta):
            for _ in range(10):
                F, J, gb, _ = model(y, beta, *args)
                if norm(F) < b("1e-100"):
                    return y, J, gb
                dx = J.mid().solve(F.mid())
                y = [(u - dx[i, 0]).mid() for i, u in enumerate(y)]
            raise ArithmeticError("graph refinement failed")

        # Locate a stationary point. Newton is only a source of seeds.
        for _ in range(7):
            y, J, gb = refine(y, beta)
            v = J.mid().solve(-gb.mid())
            va = v[len(y) - 1, 0]
            if abs(va) < b("1e-65"):
                break
            _, g2 = jet(y, beta, v.entries(), b(1), *args)
            acc = J.mid().solve(-2 * g2.mid())
            beta = (beta - va / acc[len(y) - 1, 0]).mid()
        else:
            raise ArithmeticError("stationary point refinement failed")

        def enclose(y, B, rad):
            # The stored Arb boxes contain the ideal sup-norm Y-ball.
            # The same preconditioner works at every beta in B.
            Y = [u + b(0, rad) for u in y]
            F, _, _, _ = model(y, B, *args)
            _, J, gb, D = model(Y, B, *args)
            C = J.mid().inv().mid()
            ratio = norm(C * F) / b(rad) + norm(identity(len(y)) - C * J)
            assert ratio < 1, ("graph test", ratio)
            assert 0 < D < abs(lam)
            v = J.solve(-gb)
            return Y, J, v, ratio

        h = b("1e-55")
        B = beta + b(0, h)
        Y, J, v, ratio = enclose(y, B, "1e-40")
        # If G(Y(beta),beta)=0 then J Y'' = -D^2 G[(v,1),(v,1)].
        _, g2 = jet(Y, B, v.entries(), b(1), *args)
        acc = J.solve(-2 * g2)
        curvature = acc[len(y) - 1, 0]
        assert curvature < 0, curvature
        # The endpoint boxes lie strictly inside the uniform graph box.
        # This identifies both endpoint roots with the same graph.
        slopes = []
        for sign in (-1, 1):
            endpoint = (beta + sign * h).mid()
            assert B.contains(endpoint) and sign * (endpoint - beta) > 0
            center, _, _ = refine(y, endpoint)
            U, _, w, _ = enclose(center, endpoint, "1e-86")
            assert all(abs(u - c).abs_upper() < b("1e-40") for u, c in zip(U, y))
            slope = w[len(y) - 1, 0]
            assert sign * slope < 0, slope
            slopes.append(slope.str(14))
        k = verify_flights(Y, B, word, s, direction)
        return {
            "status": "certified maximum",
            "beta": B.str(56),
            "fraction": Y[-1].str(41),
            "d2_fraction_d_beta2": curvature.str(20),
            "endpoint_slopes": slopes,
            "ratio_upper": ratio.upper().str(12),
            "peaks": k,
            "lambda_signed": lam.str(3),
        }
