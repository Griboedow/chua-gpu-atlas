"""Numerical diagram checks. A polynomial match alone cannot identify a knot."""

import random
from collections import deque
from functools import lru_cache
from math import gcd

import regina
from model import blocks
from polygon import diagram
from spherogram import Link
from torus import recognize


def to_regina(link):
    if not link.crossings:
        return regina.Link(1)
    return regina.Link.fromPD([[i + 1 for i in v] for v in link.PD_code()])


def reference(p, q):
    link = Link(f"T({p},{abs(q)})")
    return to_regina(link.mirror() if q < 0 else link)


@lru_cache(None)
def targets(n):
    return {
        reference(p, q).sig(False): f"T({p},{q})"
        for p in range(2, 7)
        for q in range(-13, 14)
        if abs(q) > p and (p - 1) * abs(q) == n and gcd(p, q) == 1
    }


def match(obj, limit):
    """Match a standard diagram via type III moves. Preserve handedness."""
    if 3 <= obj.size() <= 50:
        braid = Link(obj.pdData()).braid_word()
        if braid and to_regina(Link(braid_closure=braid)).sig(False) == obj.sig(False):
            result = recognize(braid)
            if result:
                return result
    want = targets(obj.size())
    if not want:
        return None
    frontier = deque([obj])
    seen = {obj.sig(False)}
    while frontier:
        cur = frontier.popleft()
        sig = cur.sig(False)
        if sig in want:
            return want[sig]
        if len(seen) >= limit:
            return None
        for c in cur.crossings():
            for side in (0, 1):
                alt = cur.withR3(c, side)
                if alt is not None and alt.sig(False) not in seen:
                    seen.add(alt.sig(False))
                    frontier.append(alt)
    return None


def analyze(link, limit=1500):
    regina.RandomEngine.reseedWithDefault()
    obj = to_regina(link)
    raw = obj.size()
    obj.simplify()
    if obj.size() > 80:
        raise ValueError("diagram simplification budget")
    if obj.size() == 0:
        return {
            "raw": raw,
            "crossings": 0,
            "knot": "unknot",
            "jones": "1",
            "signature": obj.sig(False),
        }
    reduced = Link(obj.pdData())
    for attempt in range(8):
        parts = reduced.copy().deconnect_sum()
        names = [match(to_regina(p), limit) for p in parts]
        if names and all(names):
            name = " # ".join(sorted(names))
            break
        name = "unresolved"
        if attempt < 7:
            random.seed(100 + attempt)
            reduced.simplify("global", type_III_limit=50)
            if not reduced.crossings:
                name = "unknot"
                break
    obj = to_regina(reduced)
    return {
        "raw": raw,
        "crossings": obj.size(),
        "knot": name,
        "jones": str(obj.jones()),
        "signature": obj.sig(False),
    }


def model_diagram(word):
    right, left = blocks(word)
    if not right + left:
        return Link([])
    return Link(braid_closure=right + left)


def compare(row, word):
    records = [analyze(model_diagram(word))]
    for n, views in [
        (96, [0, 2]) if len(word) <= 10 else (192, [3, 2]),
        (192, [1, 3]) if len(word) <= 10 else (384, [1, 0]),
    ]:
        for v in views:
            try:
                result = analyze(diagram(row, samples=n, view=v))
                records.append(dict(**result, view=v, samples=n))
                break
            except ValueError as ex:
                if str(ex) != "diagram simplification budget":
                    raise
        else:
            raise ValueError("unresolved diagram")
    return records
