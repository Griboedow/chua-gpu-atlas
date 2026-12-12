"""Verify the knot names of all 423 card and critical-word polygons."""

import argparse
import hashlib
import json
import re
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from itertools import permutations
from pathlib import Path

from extend import integer_diagram, records, regina, to_regina
from knots import reference
from punctures import one
from spherogram import Link
from torus import action


def signature(diagram):
    """Keep both handedness and traversal direction."""
    assert diagram.isClassical() and diagram.countComponents() == 1
    return diagram.sig(False, False)


def parameters(label):
    p, q = map(int, re.fullmatch(r"T\((\d+),(-?\d+)\)", label).groups())
    return p, q


@lru_cache(None)
def sums(label):
    """Splice two oriented standard diagrams, trying each cut on the second."""
    left, right = [reference(*parameters(name)) for name in label.split(" # ")]
    signs = [c.sign() for part in (left, right) for c in part.crossings()]
    m = left.size()
    a = left.gaussData()
    b = [v + m if v > 0 else v - m for v in right.gaussData()]
    targets = {}
    for k in range(len(b)):
        joint = regina.Link.fromData(signs, [a + b[k:] + b[:k]])
        targets.setdefault(signature(joint), k)
    return targets


def conjugators(braid, n):
    """Trial words only. Each successful conjugacy is checked directly."""
    for length in range(len(braid)):
        prefix = braid[:length]
        for perm in permutations(range(n)):
            order = list(perm)
            word = []
            for i in range(n):
                for j in range(order.index(i), i, -1):
                    word.append(j)
                    order[j - 1], order[j] = order[j], order[j - 1]
            yield prefix + word
            yield prefix + [-g for g in word]


def torus(sig, p, q, witness):
    """Identify a braid closure by a signed conjugacy in the braid group."""
    assert q < 0 and p >= 3
    if witness is None:
        braid = Link(regina.Link.fromSig(sig).pdData()).braid_word()
        trials = conjugators(braid, p)
    else:
        braid = witness["braid"]
        trials = [witness["conjugator"]]
    assert braid and all(type(g) is int and 0 < abs(g) < p for g in braid)
    assert signature(to_regina(Link(braid_closure=braid))) == sig
    standard = list(range(1 - p, 0)) * abs(q)
    assert signature(to_regina(Link(braid_closure=standard))) == signature(
        reference(p, q)
    )
    for word in trials:
        assert all(type(g) is int and 0 < abs(g) < p for g in word)
        if action(braid + word, p) == action(word + standard, p):
            return {"braid": braid, "conjugator": word}
    raise ArithmeticError("no conjugacy witness")


def named(knot, label, witness):
    """Prove a proposed name for the supplied reduced diagram."""
    sig = signature(knot)
    extra = {}
    if label == "unknot":
        if knot.size() != 0:
            return None
    elif " # " in label:
        if sig not in sums(label):
            return None
        extra["cut"] = sums(label)[sig]
    else:
        p, q = parameters(label)
        if knot.size() != (p - 1) * abs(q):
            return None
        if p == 2:
            if sig != signature(reference(p, q)):
                return None
        else:
            extra = torus(sig, p, q, witness)
    return {
        "knot": label,
        "reduced_crossings": knot.size(),
        "signature": sig,
        **extra,
    }


def identify(points, sign, label, view, witness):
    diagram = integer_diagram(points, view)
    if sign < 0 and diagram.crossings:
        diagram = diagram.mirror()
    knot = to_regina(diagram)
    initial = knot.size()
    regina.RandomEngine.reseedWithDefault()
    knot.simplify()
    if " # " in label and knot.size() == 7:
        knot.simplifyExhaustive(1)
    proof = named(knot, label, witness)
    if proof is not None:
        return {"knot": label, "projection": view, "crossings": initial, **proof}
    return None


def verify(task, *, cache):
    key, box, archived, word, root, witness = task
    if cache:
        raw = (cache / (key + ".json")).read_text()
    else:
        raw, _ = one(key, root, box, archived, word, full=True)
    digest = hashlib.sha256(raw.encode()).hexdigest()
    assert digest == box["polygon_sha256"] == archived["sha256"]
    assert box["sign"] == archived["sign"] and box["sign"] in (-1, 1)
    points = json.loads(raw)
    views = [witness["projection"]] if witness else (3, 1, 0, 2)
    for view in views:
        assert type(view) is int and 0 <= view < 4
        out = identify(points, box["sign"], box["knot"], view, witness)
        if out is not None:
            out.update(sha256=digest, sign=box["sign"])
            assert witness is None or out == witness, key
            return key, out
    raise ArithmeticError("unverified knot " + key)


def audit(args):
    boxes = records("chua-robust/boxes.json") | records("chua-robust/more.json")
    archive = records("chua-extended-knots/jones.json")
    words = records("chua-separation/words.json")
    roots = {}
    if args.roots:
        roots = {r["id"]: r for r in json.loads(args.roots.read_text())}
    assert len(boxes) == 423
    proofs = {}
    if not args.discover:
        proofs = records("chua-extended-knots/diagrams.json")
        assert proofs.keys() == boxes.keys()
    if args.diagrams_only:
        assert not args.discover
        for key, row in proofs.items():
            box, marker = boxes[key], archive[key]
            assert row["sha256"] == box["polygon_sha256"] == marker["sha256"]
            assert row["sign"] == box["sign"] == marker["sign"] in (-1, 1)
            reduced = regina.Link.fromSig(row["signature"])
            check = named(reduced, box["knot"], row)
            assert check and all(row[k] == v for k, v in check.items()), key
        return proofs
    tasks = [
        (k, boxes[k], archive[k], words[k], roots.get(k), proofs.get(k))
        for k in sorted(boxes)
    ]
    with ProcessPoolExecutor(args.jobs) as pool:
        return dict(pool.map(partial(verify, cache=args.cache), tasks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--roots", type=Path, help="Repeat the full interval proof")
    source.add_argument("--cache", type=Path, help="Use polygons from punctures.py")
    source.add_argument(
        "--diagrams-only", action="store_true", help="Assume the archived reductions"
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--discover", action="store_true", help="Find fresh witnesses")
    print(json.dumps(audit(parser.parse_args()), indent=2))
