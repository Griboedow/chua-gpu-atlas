"""Recognize torus braids by equality of powers in Artin's faithful action."""

from math import gcd


def action(word, n, limit=50000):
    images = [[i + 1] for i in range(n)]

    def conjugate(x, y):
        out = []
        for a in x + y + [-i for i in x[::-1]]:
            if out and out[-1] == -a:
                out.pop()
            else:
                out.append(a)
        if len(out) > limit:
            raise OverflowError("free word budget")
        return out

    for a in word:
        i = abs(a) - 1
        if not (0 <= i < n - 1):
            raise ValueError("invalid braid generator")
        x, y = images[i : i + 2]
        if a > 0:
            images[i : i + 2] = [conjugate(x, y), x]
        else:
            images[i : i + 2] = [y, conjugate([-v for v in y[::-1]], x)]
    return images


def recognize(word):
    if not word:
        return None
    n = max(map(abs, word)) + 1
    e = sum(1 if i > 0 else -1 for i in word)
    q, r = divmod(e, n - 1)
    if r or not q or gcd(n, q) != 1:
        return None
    target = list(range(1, n))
    if q < 0:
        target = [-i for i in target[::-1]]
    try:
        if action(word * n, n) != action(target * (abs(q) * n), n):
            return None
    except OverflowError:
        return None
    if abs(q) == 1:
        return "unknot"
    a, b = sorted([n, abs(q)])
    return f"T({a},{b if q > 0 else -b})"
