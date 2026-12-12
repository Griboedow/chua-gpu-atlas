"""Second order Taylor models in four real variables with an extra input box.

p stores constant, linear and quadratic coefficients. r bounds the truncation
error at the affine predictor, d bounds the further change inside its tube.
Each normalized input lies in [-1,1]. x encloses the polynomial plus r.
"""

from itertools import combinations_with_replacement

from flint import acb as z
from flint import arb as b

I = b(0, 1)
pairs = list(combinations_with_replacement(range(4), 2))


class J:
    def __init__(self, x, v=None, r=0, d=0):
        if v is None:
            v = [z(0)] * 4
        self.p = [z(x)] + v + [z(0)] * 10 if len(v) == 4 else v
        self.r = z(0).union(z(r))
        self.d = z(0).union(z(d))
        self.l = sum((c * I for c in self.p[1:5]), z(0))
        self.q = sum((c * I for c in self.p[5:]), z(0))
        self.x = self.p[0] + self.l + self.q + self.r

    def __neg__(self):
        return self * (-1)

    def __add__(self, y):
        if not isinstance(y, J):
            p = self.p.copy()
            p[0] += y
            return J(0, p, self.r, self.d)
        return J(0, [u + v for u, v in zip(self.p, y.p)], self.r + y.r, self.d + y.d)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        a = self.p
        if not isinstance(y, J):
            return J(0, [c * y for c in a], self.r * y, self.d * y)
        c = y.p
        p = [u * c[0] + v * a[0] for u, v in zip(a, c)]
        p[0] = a[0] * c[0]
        for k, (i, j) in enumerate(pairs):
            p[5 + k] += a[1 + i] * c[1 + j]
            if i != j:
                p[5 + k] += a[1 + j] * c[1 + i]
        e = (
            self.r * y.x
            + (a[0] + self.l + self.q) * y.r
            + self.l * y.q
            + self.q * (y.l + y.q)
        )
        d = self.d * (y.x + y.d) + self.x * y.d
        return J(0, p, e, d)

    __rmul__ = __mul__

    def series(self, c0, c1, c2, c3):
        d = self.l + self.q + self.r
        p = J(0, [z(0)] + self.p[1:], self.r)
        q = p * p
        z0 = p * c1 + q * c2 + c0
        z0.r += c3 * d * d * d
        z0.x += c3 * d * d * d
        return z0

    def inv(self):
        t = 1 / self.p[0]
        u = self.series(t, -t * t, t**3, -(t**3) / self.x)
        u.d = -self.d / (self.x * (self.x + self.d))
        return u

    def __truediv__(self, y):
        return self * (y.inv() if isinstance(y, J) else z(1) / y)

    def __rtruediv__(self, y):
        return self.inv() * y

    def exp(self):
        t = self.p[0].exp()
        u = self.series(t, t, t / 2, self.x.exp() / 6)
        u.d = self.d * (self.x + self.d).exp()
        return u

    def sqrt(self):
        assert (self.x + self.d).real > 0 and (self.x + self.d).imag.is_zero()
        t = self.p[0].sqrt()
        u = self.series(t, 1 / (2 * t), -1 / (8 * t**3), 1 / (16 * self.x.sqrt() ** 5))
        u.d = self.d / (2 * (self.x + self.d).sqrt())
        return u
