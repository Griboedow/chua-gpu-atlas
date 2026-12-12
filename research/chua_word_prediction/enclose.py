"""Verify fixed-parameter attracting cycles from the Chua inverse solver JSON.
For use by verify.py and the separate search by peak count.
Requires python-flint. Do not run with -O. Classical transect:
alpha=9, m0=-8/7, m1=-5/7, gamma=0. Each listed outer flight is followed
by one central flight. A symmetric word closes after inversion of the
starting state. A nonsymmetric word closes directly.
The solver's printed beta is read as exact decimal and independently
checked on a tiny interval around that value. Stored times, (y,z) starts
and any reported residuals, peak counts and multipliers are untrusted.
"""

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.dps = 90


def identity(n):
    z = mat(n, n)
    for i in range(n):
        z[i, i] = 1
    return z


def norm(A):
    return max(
        sum(A[i, j].abs_upper() for j in range(A.ncols())).upper()
        for i in range(A.nrows())
    )


def field(beta, r):
    a = b(9)
    m0 = b(-8) / 7
    m1 = b(-5) / 7
    c = r * (m1 - m0) / (1 + m1)
    return (
        mat([[-a * (1 + (m1 if r else m0)), a, 0], [1, -1, 1], [0, -beta, 0]]),
        mat([[c], [0], [-c]]),
    )


def propagate(A, v, t):
    # Bound exp(A t)v by centering t and bounding the fifth and higher terms.
    W = (A * t.mid()).exp() * v
    Y = Z = W
    dt = b(0, t.rad())
    for i in range(1, 5):
        Z = A * Z * (dt / i)
        Y = Y + Z
    a = norm(A) * t.rad()
    rem = b(0, norm(W) * a.exp() * a**5 / 120)
    return Y + mat([[rem] * v.ncols() for _ in range(3)])


def certify_path(A, c, v, t, r, entry, exit):
    # On a cell touching an endpoint, strict monotonicity + exact
    # endpoint section gives the one-sided inequality. On other cells
    # the affine state itself must be in the required open region.
    stack = [(b(0), b(1), 0)]
    accepted = 0
    extrema = 0
    zeros = []
    while stack:
        turn = False
        l, h, k = stack.pop()
        assert k < max(32, ctx.dps), (l, h)
        p = propagate(A, v, l.union(h) * t)
        x = p[0, 0] + c[0, 0]
        dx = (A * p)[0, 0]
        if r:
            ok = r * x > 1 or (l == 0 and r * dx > 0) or (h == 1 and r * dx < 0)
        else:
            lo = (
                x > -1
                or (l == 0 and entry == -1 and dx > 0)
                or (h == 1 and exit == -1 and dx < 0)
            )
            hi = (
                x < 1
                or (l == 0 and entry == 1 and dx < 0)
                or (h == 1 and exit == 1 and dx > 0)
            )
            ok = lo and hi
        # Isolate all voltage extrema by ruling out zeros of dx/dt or
        # using a strict sign for d²x/dt² together with endpoint signs.
        if ok and dx.contains(0):
            if (A * (A * p))[0, 0].contains(0):
                ok = False
            else:
                dl = (A * propagate(A, v, l * t))[0, 0]
                dh = (A * propagate(A, v, h * t))[0, 0]
                if dl.contains(0) or dh.contains(0):
                    ok = False
                elif dl * dh < 0:
                    turn = True
                else:
                    assert dl * dh > 0
        # On central flights, isolate all crossings of x=0 as well.
        if ok and r == 0 and x.contains(0):
            if dx.contains(0):
                ok = False
            else:
                xl = propagate(A, v, l * t)[0, 0]
                xh = propagate(A, v, h * t)[0, 0]
                if xl.contains(0) or xh.contains(0):
                    ok = False
                elif xl * xh < 0:
                    time = l.union(h) * t
                    for _ in range(12):
                        mid = time.mid()
                        vel = (A * propagate(A, v, time))[0, 0]
                        if vel.contains(0):
                            break
                        time = time.intersection(mid - propagate(A, v, mid)[0, 0] / vel)
                        if time.rad() < b("1e-22"):
                            break
                    yy = propagate(A, v, time)[1, 0]
                    if yy.contains(0):
                        ok = False
                    else:
                        zeros.append(abs(yy))
                else:
                    assert xl * xh > 0
        if ok:
            accepted += 1
            extrema += int(turn)
        else:
            # Keep subdivision endpoints away from turns and section hits.
            # A zero exactly at a midpoint defeats repeated bisection. The
            # fraction 1/2 is tried first, then dyadics in the middle half.
            for level in range(1, ctx.dps.bit_length() + 1):
                scale = 2**level
                for j in range(
                    1 if level <= 2 else scale // 4 + 1, 3 * scale // 4 + 1, 2
                ):
                    m = l + (h - l) * j / scale
                    v_at = propagate(A, v, m * t)
                    if not (A * v_at)[0, 0].contains(0) and (
                        r or not v_at[0, 0].contains(0)
                    ):
                        break
                else:
                    continue
                break
            else:
                raise ArithmeticError("unresolved subdivision point")
            stack.extend([(l, m, k + 1), (m, h, k + 1)])
    return accepted, extrema, zeros


def flight(A, c, q, entry, exit, tm, r, sign, path):
    v = mat([[entry], [q[0]], [q[1]]]) - c
    ref = (A * tm).exp() * v
    g = ref[0, 0] + c[0, 0] - exit
    delta = 2 * (g / (A * ref)[0, 0]).abs_upper() + b(10) ** (-ctx.dps + 5)
    T = tm + b(0, delta)
    D = (A * propagate(A, v, T))[0, 0]
    assert not D.contains(0)
    N = tm - g / D
    assert T.contains_interior(N)
    p = propagate(A, v, N)
    d = A * p
    speed = d[0, 0]
    assert not speed.contains(0)
    # Enter the outer region pointing outwards; enter the central region
    # pointing inwards. Test the terminal speed before any inversion.
    assert (1 if r else -1) * entry * (A * v)[0, 0] > 0
    assert (-1 if r else 1) * exit * speed > 0
    y = sign * (p[1, 0] + c[1, 0])
    z = sign * (p[2, 0] + c[2, 0])
    count = certify_path(A, c, v, N, r, entry, exit) if path else (0, 0)
    V = propagate(A, mat([[0, 0], [1, 0], [0, 1]]), N)
    G = mat(
        [
            [sign * (V[i, j] - d[i, 0] * V[0, j] / speed) for j in range(2)]
            for i in [1, 2]
        ]
    )
    return (y, z), G, N, speed, count


def arcs_and_starts(entry, root):
    code = entry["code"]
    m = 2 * len(code)
    assert m > 0 and all(isinstance(k, int) and abs(k) == 1 for k in code)
    assert type(entry["symmetric"]) is bool
    signs = [1 if k > 0 else -1 for k in code]
    final = -1 if entry["symmetric"] else 1
    signs.append(signs[0] * final)
    arcs = []
    for i, sign in enumerate(signs[:-1]):
        arcs.extend(
            (
                (sign, sign, sign, 1),
                (sign, signs[i + 1], 0, final if i == len(code) - 1 else 1),
            )
        )
    start = mat(
        [
            [b(u).mid()]
            for p, t in zip(root["starts_yz"], root["times"])
            for u in (*p, t)
        ]
    )
    assert start.nrows() == 3 * m
    return arcs, start


def refine(start, arcs, beta, field_fn=field):
    # Newton iterations only locate centers and have no certifying role.
    m = len(arcs)
    f = mat(3 * m, 1)
    J = mat(3 * m, 3 * m)
    x = start
    fields = {r: field_fn(beta.mid(), r) for r in (-1, 0, 1)}
    for _ in range(14):
        for i, (entry, exit, r, sign) in enumerate(arcs):
            A, c = fields[r]
            n = 3 * i
            k = 3 * ((i + 1) % m)
            E = (A * x[n + 2, 0]).exp()
            v = E * (mat([[entry], [x[n, 0]], [x[n + 1, 0]]]) - c)
            d = A * v
            f[n, 0] = v[0, 0] + c[0, 0] - exit
            for j in (0, 1):
                f[n + 1 + j, 0] = v[1 + j, 0] + c[1 + j, 0] - sign * x[k + j, 0]
                J[n + 1 + j, k + j] = -sign
            for j in (0, 1, 2):
                J[n + j, n] = E[j, 1]
                J[n + j, n + 1] = E[j, 2]
                J[n + j, n + 2] = d[j, 0]
        if norm(f) < b(10) ** (-ctx.dps + 12):
            break
        x = (x - J.mid().solve(f.mid())).mid()
    assert norm(x - start) < b("1e-4"), "large seed change"
    return x


def certify(entry, root, qr="1e-40", br="1e-56", *, field_fn=None, witness=None):
    """Check a beta interval. Optionally collect the enclosed flights.

    A field_fn(beta, region) returns the interval matrix and equilibrium.
    The returned witness includes section coordinates before seam inversion.
    """
    field_fn = field if field_fn is None else field_fn
    enclosed = []
    beta = b(str(root["beta"]), br)
    rad = b(qr)
    center_beta = b(str(root["beta"]))
    assert beta.contains(center_beta - b(br)) and beta.contains(center_beta + b(br))
    fields = {r: field_fn(beta, r) for r in (-1, 0, 1)}
    arcs, start = arcs_and_starts(entry, root)
    x = refine(start, arcs, beta, field_fn)
    m = len(arcs)
    dim = 2 * m
    points = [(x[3 * i, 0], x[3 * i + 1, 0]) for i in range(m)]
    base = [(q[0] + b(0, rad), q[1] + b(0, rad)) for q in points]
    J = mat(dim, dim)
    f = mat(dim, 1)
    derivatives = []
    T = b(0)
    cells = 0
    speeds = []
    turns = []
    sections = []
    log_volume = b(0)
    for i, (entry_x, exit_x, r, sign) in enumerate(arcs):
        A, c = fields[r]
        k = (i + 1) % m
        tm = x[3 * i + 2, 0]
        center = flight(A, c, points[i], entry_x, exit_x, tm, r, sign, False)[0]
        _, G, t, s, ct = flight(A, c, base[i], entry_x, exit_x, tm, r, sign, True)
        assert t > 0
        enclosed.append((A, c, base[i], entry_x, exit_x, t, r, sign))
        log_volume += t * A.trace()
        T += t
        derivatives.append(G)
        cells += ct[0]
        turns.append(ct[1])
        sections.append(ct[2])
        speeds.append(s.abs_lower())
        for a in range(2):
            f[2 * i + a, 0] = center[a] - points[k][a]
            J[2 * i + a, 2 * k + a] = -1
            for z in range(2):
                J[2 * i + a, 2 * i + z] = G[a, z]
    assert all(v % 2 == 1 for v in turns[::2]), "odd number of outer extrema"
    # Test all distinct outward section hits, including inversion in the
    # symmetric case. Earlier closure would repeat the starting hit.
    hits = [(arcs[i][0], *base[i]) for i in range(0, m, 2)]
    # For direct closure, also exclude a half-period inversion symmetry.
    hits += [(-r, -y, -z) for r, y, z in hits]
    for i, (r, y, z) in enumerate(hits):
        for s, u, v in hits[i + 1 :]:
            assert r != s or not y.overlaps(u) or not z.overlaps(v), (
                "primitive period unresolved"
            )
    factor = 2 if entry["symmetric"] else 1
    assert (sum(turns) * factor) % 2 == 0
    C = J.mid().inv().mid()
    contraction = norm(identity(dim) - C * J)
    ratio = norm(C * f) / rad + contraction
    while len(derivatives) > 1:
        derivatives = [
            derivatives[i + 1] * derivatives[i]
            if i + 1 < len(derivatives)
            else derivatives[i]
            for i in range(0, len(derivatives), 2)
        ]
    M = derivatives[0]
    trace = M.trace()
    det = M.det()
    # Liouville's formula for the signed return provides an independent
    # orientation check even if direct determinant bounds include zero.
    # Integrate the constant trace within each affine flight.
    orientation = -1 if entry["symmetric"] else 1
    liouville = orientation * log_volume.exp()
    det = det.intersection(liouville)
    assert orientation * det > 0
    assert ratio < 1, ("Krawczyk", str(ratio), str(contraction))
    assert 1 - trace + det > 0 and 1 + trace + det > 0 and 1 - det > 0, (
        "Schur",
        str(trace),
        str(det),
    )
    crossings = [x for group in sections for x in group]
    assert (factor * len(crossings)) % 2 == 0
    if witness is not None:
        witness.extend(enclosed)
    return {
        "normalized_y": [[y.str(28) for y in group] for group in sections],
        "upward_returns": factor * len(crossings) // 2,
        "beta": str(root["beta"]),
        "beta_radius": br,
        "box_radius": qr,
        "krawczyk_ratio_upper": str(ratio.upper()),
        "contraction_upper": str(contraction.upper()),
        "full_period": str(factor * T),
        "flights": m,
        "voltage_extrema_per_flight": turns,
        "outer_word": [r * ((v + 1) // 2) for r, v in zip(entry["code"], turns[::2])],
        "full_period_x_maxima": sum(turns) * factor // 2,
        "time_cells": cells,
        "minimum_abs_event_velocity_lower": str(min(speeds)),
        "trace_signed": str(trace),
        "determinant_signed": str(det),
        "status": "passed",
    }
