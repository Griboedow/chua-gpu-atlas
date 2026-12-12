"""Uniform bounds for the second family of windows on the classical Chua line."""

from operator import index

from flint import arb as b
from flint import ctx

BETA = "14.30791557170643124847653495374150155741193872178603602416824309402916101072092134989194934168244383215176997937332161314042078"
LAMBDA = "1.725207255881778576702821955563040777824290383858861843342915246472929285901362582081527045021782704945590522241616254106792363"
EXCURSION = 22
MIN_RETURNS = 47
DISTANCE = ("2.46604e-8", "2.46638e-8")
WIDTH = ("2.00970e-13", "2.01031e-13")


def enclosures(returns):
    """Enclose the signed offset, location of the entire window and its width."""
    count = index(returns)
    if count < MIN_RETURNS:
        raise ValueError(f"Requires at least {MIN_RETURNS} upward returns")
    with ctx.workdps(145):
        scale = b(LAMBDA, "8e-99") ** (EXCURSION - count)
        offset = (-1 if count % 2 else 1) * b(DISTANCE[0]).union(b(DISTANCE[1])) * scale
        location = b(BETA, "5e-102") + offset
        width = b(WIDTH[0]).union(b(WIDTH[1])) * scale**2
        if not (scale > 0 and width > 0):
            raise ArithmeticError("Increase precision to separate the window from zero")
        return offset, location, width
