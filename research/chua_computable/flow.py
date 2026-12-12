"""Reference Chua return with arbitrary dyadic interval precision.

No floating-point guesses or pre-tabulated flight times. This favors a small
independent search primitive over the speed of the project's Arb solvers.
"""

from dataclasses import dataclass
from fractions import Fraction as Q


class Inconclusive(Exception):
    """The current finite witness or precision did not suffice."""


def need(statement):
    if not statement:
        raise Inconclusive()


def ceiling(a, b):
    return -((-a) // b)


class I:
    """Closed interval [lo/scale, hi/scale]. Set precision before building any I."""

    __slots__ = ("hi", "lo")
    scale = 1 << 64

    @classmethod
    def precision(cls, bits):
        need(isinstance(bits, int) and bits >= 16)
        cls.scale = 1 << bits

    @classmethod
    def raw(cls, lo, hi):
        need(lo <= hi)
        z = object.__new__(cls)
        z.lo, z.hi = lo, hi
        return z

    def __init__(self, lo, hi=None):
        lo = Q(lo)
        hi = lo if hi is None else Q(hi)
        need(lo <= hi)
        self.lo = (lo.numerator * self.scale) // lo.denominator
        self.hi = ceiling(hi.numerator * self.scale, hi.denominator)

    def __add__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        z = interval(other)
        return I.raw(self.lo + z.lo, self.hi + z.hi)

    __radd__ = __add__

    def __neg__(self):
        return I.raw(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        if isinstance(other, int):
            a, b = self.lo * other, self.hi * other
            return I.raw(min(a, b), max(a, b))
        z = interval(other)
        vals = self.lo*z.lo, self.lo*z.hi, self.hi*z.lo, self.hi*z.hi
        return I.raw(min(vals) // self.scale, ceiling(max(vals), self.scale))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I.raw(self.lo // other, ceiling(self.hi, other))
        z = interval(other)
        need(z.minabs() > 0)
        pairs = [(a*self.scale, b) for a in (self.lo, self.hi)
                 for b in (z.lo, z.hi)]
        return I.raw(min(a//b for a, b in pairs), max(ceiling(a, b) for a, b in pairs))

    def __rtruediv__(self, other):
        return interval(other) / self

    def intersection(self, other):
        return I.raw(max(self.lo, other.lo), min(self.hi, other.hi))

    def mid(self):
        m = (self.lo + self.hi) // 2
        return I.raw(m, m)

    def minabs(self):
        return Q(max(0, self.lo, -self.hi), self.scale)

    def mag(self):
        return Q(max(-self.lo, self.hi), self.scale)

    def positive(self):
        return self.lo > 0

    def inside(self, left, right):
        return self.lo > left * self.scale and self.hi < right * self.scale


def interval(z):
    return z if isinstance(z, I) else I(z)


@dataclass(frozen=True)
class Jet:
    """Encloses value and three derivatives with respect to two directions."""

    v: I
    x: I
    b: I
    xx: I

    def __init__(self, v, x=0, b=0, xx=0):
        for name, a in zip(("v", "x", "b", "xx"), (v, x, b, xx)):
            object.__setattr__(self, name, interval(a))

    def __add__(self, other):
        if isinstance(other, Jet):
            return Jet(self.v+other.v, self.x+other.x, self.b+other.b, self.xx+other.xx)
        return Jet(self.v+other, self.x, self.b, self.xx)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.x, -self.b, -self.xx)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Jet):
            return Jet(self.v*other.v, self.x*other.v+self.v*other.x,
                       self.b*other.v+self.v*other.b,
                       self.xx*other.v+2*self.x*other.x+self.v*other.xx)
        return Jet(self.v*other, self.x*other, self.b*other, self.xx*other)

    __rmul__ = __mul__

    def __truediv__(self, k):
        return Jet(self.v/k, self.x/k, self.b/k, self.xx/k)

    def pad(self, radius):
        return Jet(self.v+radius, self.x+radius, self.b+radius, self.xx+radius)

    def norm_units(self):
        # The l1 norm with the second derivative divided by 2 is submultiplicative.
        def upper(z):
            return max(-z.lo, z.hi)
        return upper(self.v) + upper(self.x) + upper(self.b) + ceiling(upper(self.xx), 2)

    def intersection(self, a):
        return Jet(self.v.intersection(a.v), self.x.intersection(a.x),
                   self.b.intersection(a.b), self.xx.intersection(a.xx))


def field(point, beta, exterior):
    x, y, z = point
    return ((-18*x+27 if exterior else 9*x)/7+9*y, x-y+z, -beta*y)


def flow(point, beta, exterior, time):
    """Taylor series with a norm bound on the next term and its tail."""
    if time.lo != time.hi and time.lo >= 0:
        center = time.mid()
        initial = flow(point, beta, exterior, center)
        return flow(initial, beta, exterior, time-center)
    size = I.scale.bit_length()
    if isinstance(beta, Jet):
        norm_beta = beta.norm_units()
        magnitude = Jet.norm_units
        pad = Jet.pad
    else:
        norm_beta = max(-beta.lo, beta.hi)
        magnitude = lambda z: max(-z.lo, z.hi)
        pad = I.__add__
    # The affine forcing appears only in the first term.
    bound = max(norm_beta, 12 * I.scale) * max(-time.lo, time.hi)
    s = point
    d = field(point, beta, exterior)
    for k in range(1, 4*size + 1):
        term = tuple(w*time/k for w in d)
        # Second derivatives cost a factor two in addition to the geometric sum.
        if 2*bound < (k+1)*I.scale**2:
            err = 4*max(map(magnitude, term))
            if err < 1 << (size//3) or k == 4*size:
                radius = I.raw(-err, err)
                return tuple(pad(w, radius) for w in s)
        s = tuple(a+b for a, b in zip(s, term))
        x, y, z = term
        d = ((-18 if exterior else 9)*x/7 + 9*y, x-y+z, -beta*y)
    raise Inconclusive()


def bracket(point, beta, exterior, target, sign):
    """Exclude earlier hits of target by intervals and a strict launch collar.

    The common disk theorem supplies the itinerary and transversality. We
    still isolate the first positive hit of the specified terminal plane.
    """
    budget = I.scale.bit_length()
    for level in range(1, budget.bit_length()+1):
        step = I.scale >> level
        launch = point[0].lo == point[0].hi == target*I.scale
        for i in range(budget * (1 << level)):
            left = i*step
            cell = I.raw(left, left+step)
            p = flow(point, beta, exterior, cell)
            if launch and (-sign*field(p, beta, exterior)[0]).positive():
                continue
            launch = False
            if (sign*(target-p[0])).positive():
                continue
            # A root on a grid boundary is allowed. Include the previous cell
            # and one extra cell. All preceding cells were excluded above.
            if i == 0:
                break
            time = I.raw(left-step, left+2*step)
            lo, hi = I.raw(time.lo, time.lo), I.raw(time.hi, time.hi)
            speed = field(flow(point, beta, exterior, time), beta, exterior)[0]
            if not (sign*speed).positive() or speed.mag() >= Q(3, 2)*speed.minabs():
                break
            if not (sign*(target-flow(point, beta, exterior, lo)[0])).positive():
                break
            if not (sign*(flow(point, beta, exterior, hi)[0]-target)).positive():
                break
            for _ in range(budget+3):
                center = time.mid()
                residual = flow(point, beta, exterior, center)[0]-target
                new = time.intersection(center-residual/speed)
                if (new.lo, new.hi) == (time.lo, time.hi):
                    break
                time = new
                speed = speed.intersection(field(flow(point, beta, exterior, time), beta, exterior)[0])
                need((sign*speed).positive())
            need(time.positive())
            return time
    raise Inconclusive()


def flight(point, beta, exterior, target, sign):
    time = bracket(tuple(z.v for z in point), beta.v, exterior, target, sign)
    end = flow(point, beta, exterior, time)
    speed = field(end, beta, exterior)
    acc = field(tuple(z.v for z in speed), beta.v, exterior)
    if exterior:
        acc = (acc[0]-I(27)/7, *acc[1:])
    tx, tb = -end[0].x/speed[0].v, -end[0].b/speed[0].v
    second = [z.xx+2*v.x*tx+a*tx*tx for z, v, a in zip(end, speed, acc)]
    txx = -second[0]/speed[0].v
    return (Jet(target), *(Jet(end[i].v, end[i].x+speed[i].v*tx,
                                end[i].b+speed[i].v*tb, second[i]+speed[i].v*txx)
                           for i in (1, 2)))


def half(point, beta):
    y, z = (w.v for w in point)
    a, b = (-(664*y+200*z)/1000), (168*y/100-z)
    need(a.inside(Q("-.072661"), Q("-.066924")))
    need(b.inside(Q(".840810"), Q(".840859")))
    need(beta.v.inside(Q("14.307912"), Q("14.307922")))
    state = (Jet(0), *point)
    for i, sign in enumerate((1, -1, 1, -1, -1)):
        state = flight(state, beta, i % 2, int(i != 4), sign)
    return -state[1], -state[2]
