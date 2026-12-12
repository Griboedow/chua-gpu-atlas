"""Finite strict inequalities for the computable Chua parameter construction."""

from dataclasses import dataclass
from fractions import Fraction as Q

if __package__:
    from .flow import I, Jet, half, need
else:
    from flow import I, Jet, half, need


def inv(m):
    a, b, c, d = map(Q, m)
    det = a*d-b*c
    need(det != 0)
    return d/det, -b/det, -c/det, a/det


def mul(m, pair):
    a, b, c, d = m
    x, y = pair
    return a*x+b*y, c*x+d*y


def columns(m):
    a, b, c, d = m
    return (a, c), (b, d)


def basis(point):
    return Jet(point[0], x=1), Jet(point[1], b=1)


def jac(pair):
    return pair[0].x, pair[0].b, pair[1].x, pair[1].b


def project(pair):
    return -664*pair[0]-200*pair[1]


def sides(box):
    y0, y1, z0, z1 = box
    need(y0 < y1 and z0 < z1)
    return (y0, y1), (z0, z1)


def inside(point, box):
    return all(z.v.inside(lo, hi) for z, (lo, hi) in zip(point, sides(box)))


def outside(point, box):
    return any(z.v.hi < lo*I.scale or z.v.lo > hi*I.scale
               for z, (lo, hi) in zip(point, sides(box)))


def disjoint(point, other):
    return any(z.v.hi < w.v.lo or w.v.hi < z.v.lo for z, w in zip(point, other))


@dataclass(frozen=True)
class Blocks:
    n: int
    e: int
    departure: tuple
    local: tuple
    matrix: tuple
    eta: Q

    def geometry(self, beta):
        need(1 <= self.e < self.n and 0 < self.eta < 1)
        t = 0
        while 2**t * self.eta**2 <= 1:
            t += 1
        need(64*(1+self.e*(1+t)) < self.n)
        v = self.matrix
        vi = inv(v)
        point = basis(tuple(I(*bounds) for bounds in sides(self.local)))
        mid = half(point, Jet(beta))
        end = half(mid, Jet(beta))
        j, k = jac(mid), jac(end)
        a, c = mul(vi, mul(k, columns(v)[0]))
        b, d = mul(vi, mul(k, columns(v)[1]))
        need(a.minabs()-b.mag()/self.eta > 2*(d.mag()+c.mag()/self.eta))
        r = I(-self.eta, self.eta)
        for w in ((1, r), (r, 1)):
            direction = mul(v, w)
            x = project(direction)
            need((x*project(mul(j, direction))).positive())
            need((-x*project(mul(k, direction))).positive())

    def __call__(self, point, beta, count):
        for _ in range(count):
            need(inside(point, self.departure))
            for i in range(self.n):
                if i:
                    need(outside(point, self.departure))
                if i >= self.e:
                    need(inside(point, self.local))
                point = half(half(point, beta), beta)
        return point


def contraction(f, beta, radius, h):
    """Bounds for the saddle graph iteration in max norm."""
    square = I(-radius, radius)
    a, b, c, d = jac(f(basis((square, square)), Jet(beta)))
    det = a*d-b*c
    need(0 < det.minabs() and det.mag() < 1)
    q = max((1-h*a).mag()+abs(h)+(h*b).mag(), c.mag()+d.mag())
    need(q < 1)
    center = f((Jet(0), Jet(0)), Jet(beta))
    need(max((h*center[0].v).mag(), center[1].v.mag()) < (1-q)*radius)
    # Evaluate all normalized spatial directions simultaneously. Only xx
    # (fixed beta) is needed in addition to the parameter derivative.
    side = Jet(square, x=I(-1, 1))
    u, v = f((side, side), Jet(beta, b=1))
    return q, max((h*u.b).mag(), v.b.mag()), max((h*u.xx).mag(), v.xx.mag()), (a, b, c, d)


def graph(f, beta, radius, h, bounds, endpoint, stable, steps):
    """Enclose one endpoint of the stable or unstable graph, including jets."""
    need(endpoint.v.mag() < radius and steps > 0)
    q, db, d2, matrix = bounds
    c1 = max(1, db/(1-q), endpoint.x.mag(), endpoint.b.mag())
    c2 = max(1, d2*c1*c1/(1-q), endpoint.xx.mag())
    unknown = Jet(I(-radius, radius), I(-c1, c1), I(-c1, c1), I(-c2, c2))
    seq = [(unknown, unknown)] * (steps+1)
    seq[0] = (unknown, endpoint) if stable else (endpoint, unknown)

    def update(u, v, next_u):
        local = jac(f(basis((u.v, v.v)), Jet(beta)))
        a, b, c, d = (z.intersection(w) for z, w in zip(local, matrix))
        # Centered state update and explicit linear part for both derivatives.
        e, r = 1-h*a, -h*b
        u0, v0 = u.v.mid(), v.v.mid()
        m, n = f((Jet(u0), Jet(v0)), Jet(beta))
        # Setting the incoming second derivatives to zero gives precisely
        # the nonlinear Hessian contribution needed by the chain rule.
        w, z = f((Jet(u.v, x=u.x), Jet(v.v, x=v.x)), Jet(beta, b=1))
        new_u = Jet(u0+h*(next_u.v-m.v)+e*(u.v-u0)+r*(v.v-v0),
                    e*u.x+r*v.x+h*next_u.x,
                    e*u.b+r*v.b+h*(next_u.b-w.b),
                    e*u.xx+r*v.xx+h*(next_u.xx-w.xx))
        new_v = Jet(n.v+c*(u.v-u0)+d*(v.v-v0),
                    c*u.x+d*v.x, c*u.b+d*v.b+z.b, c*u.xx+d*v.xx+z.xx)
        return new_u, new_v

    for _ in range(steps):
        result = [[u, v] for u, v in seq]
        for i in range(len(seq)-1):
            j, k = (i, i+1) if stable else (i+1, i)
            u, v = update(*seq[j], seq[k][0])
            result[j][0] = u.intersection(seq[j][0])
            result[k][1] = v.intersection(seq[k][1])
        seq = result[:-1]
    return seq[0][0 if stable else 1]


def critical_value(separation, x0, b0, r, rho):
    need(r > 0 and rho > 0)
    beta = I(b0-rho, b0+rho)
    whole = separation(I(x0-r, x0+r), beta)
    curvature, speed = whole.xx.minabs(), whole.b.minabs()
    need(curvature > 0 and speed > 0)
    d0 = separation(I(x0), beta).x.mag()
    need(d0 < r*curvature)
    residual = separation(I(x0), I(b0)).v.mag()
    need(residual + r*(d0+r*whole.xx.mag()) < rho*speed)


@dataclass(frozen=True)
class Contact:
    m: int
    length: int
    steps: int
    center: tuple
    matrix: tuple
    radius: Q
    h: Q
    x0: Q
    b0: Q
    r: Q
    rho: Q

    def prove(self, blocks, interval):
        need(self.m > 0 and self.length > 0 and self.steps > 0)
        need(self.radius > 0 and self.r > 0 and self.rho > 0)
        need(interval[0] < self.b0-self.rho and self.b0+self.rho < interval[1])
        inverse = inv(self.matrix)

        def iterate(pair, beta, count):
            actual = tuple(x+y for x, y in zip(mul(self.matrix, pair), self.center))
            image = blocks(actual, beta, count)
            return mul(inverse, tuple(x-y for x, y in zip(image, self.center)))

        def f(pair, beta):
            return iterate(pair, beta, self.m)

        bounds = contraction(f, I(*interval), self.radius, self.h)

        def separation(x, beta):
            def branch(endpoint, stable):
                return graph(f, beta, self.radius, self.h, bounds, endpoint, stable, self.steps)

            u = Jet(x, x=1)
            a, c = iterate((u, branch(u, False)), Jet(beta, b=1), self.length)
            return a - branch(c, True)

        critical_value(separation, self.x0, self.b0, self.r, self.rho)


@dataclass(frozen=True)
class Sink:
    period: int
    center: tuple
    radius: Q
    matrix: tuple

    def prove(self, blocks, interval):
        """Uniform Krawczyk inclusion and Schur stability over the whole interval."""
        need(self.period > 0 and self.radius > 0)
        inv(self.matrix)
        beta = Jet(I(*interval))
        delta = I(-self.radius, self.radius)
        point = basis(tuple(delta+x for x in self.center))
        visited = []
        for _ in range(self.period):
            need(all(disjoint(point, other) for other in visited))
            visited.append(point)
            point = blocks(point, beta, 1)
        a, b, c, d = jac(point)
        det, trace = a*d-b*c, a+d
        need(all(z.positive() for z in (1-det, 1+det+trace, 1+det-trace)))
        m = self.matrix
        y = blocks(basis(self.center), beta, self.period)
        err = mul(m, tuple(z.v-v for z, v in zip(y, self.center)))
        h, k = mul(m, (a-1, c))
        l, r = mul(m, (b, d-1))
        q = max((1-h).mag()+l.mag(), k.mag()+(1-r).mag())
        need(max(z.mag() for z in err)+q*self.radius < self.radius)
