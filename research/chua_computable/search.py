"""Reference enumeration for the computability theorem. NOT a fast optimizer.

Without --path, check the common 100-digit prefix only. Even the root search
with --path is far beyond practical exhaustive computation.
"""

import argparse
import ast
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import count
from pathlib import Path

if __package__:
    from .certificates import Blocks, Contact, Sink
    from .flow import I, Inconclusive, need
else:
    from certificates import Blocks, Contact, Sink
    from flow import I, Inconclusive, need


def anchor():
    """Read the exact decimal string without importing the Arb implementation."""
    path = Path(__file__).resolve().parents[1] / "chua_torus_width/bounds.py"
    for line in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(line, ast.Assign) and getattr(line.targets[0], "id", None) == "BETA":
            return Q(ast.literal_eval(line.value)), Q("5e-102")
    raise ValueError("Missing reference decimal")


def common():
    beta, error = anchor()
    grid = 10**100
    lower = Q(int(beta*grid), grid)
    upper = lower+Q(1, grid)
    need(lower < beta-error and beta+error < upper)
    return lower, upper


def digits_as_text(n):
    chunks = []
    while n:
        n, tail = divmod(n, 10**9)
        chunks.append(str(tail).zfill(9))
    return "".join(reversed(chunks)).lstrip("0") or "0"


def decimal(interval, places):
    lo, hi = interval
    grid = 10**places
    digits = int(lo*grid)
    need(0 < lo < hi and hi*grid < digits+1)
    return str(digits//grid) + "." + digits_as_text(digits % grid).zfill(places)


def compositions(total, size):
    if size == 1:
        yield (total,)
    else:
        for i in range(total+1):
            for rest in compositions(total-i, size-1):
                yield (i, *rest)


def codes(size):
    for total in count():
        yield from compositions(total, size)


class Decode:
    def __init__(self, code):
        self.items = iter(code)

    def nat(self):
        return next(self.items)

    def signed(self):
        n = self.nat()
        return -(n+1)//2 if n % 2 else n//2

    def rat(self):
        return Q(self.signed(), self.nat()+1)

    def vector(self, size):
        return tuple(self.rat() for _ in range(size))

    def contact(self):
        return Contact(self.nat()+1, self.nat()+1, self.nat()+1,
                       self.vector(2), self.vector(4), *self.vector(6))

    def sink(self):
        return Sink(self.nat()+1, self.vector(2), self.rat(), self.vector(4))

    def blocks(self):
        return Blocks(self.nat()+1, self.nat()+1, self.vector(4), self.vector(4),
                      self.vector(4), self.rat())


def contained(parent, child):
    need(parent[0] < child[0] < child[1] < parent[1])


@dataclass(frozen=True)
class Node:
    interval: tuple
    blocks: Blocks
    contact: Contact
    sink: Sink | None
    bits: int

    def verify(self, parent, depth, p=0, q=1):
        I.precision(self.bits)
        if parent is None:
            need(depth == 0 and self.sink is None)
            contained(common(), self.interval)
            self.blocks.geometry(I(*self.interval))
        else:
            need(depth > 0 and self.sink is not None and self.blocks == parent.blocks)
            contained(parent.interval, self.interval)
            decimal(self.interval, 100+depth)
            need(q >= depth+2)
            contained((Q(p, q), Q(p, q)+Q(1, q**(depth+2))), self.interval)
            need(parent.sink is None or self.sink.period > 2*parent.sink.period)
            self.sink.prove(self.blocks, self.interval)
        self.contact.prove(self.blocks, self.interval)


def candidates(parent, depth):
    # Precision, interval, contact, then either blocks or (p, q, sink).
    for code in codes(1 + 4 + 27 + (28 if parent is None else 17)):
        get = Decode(code)
        bits, interval, contact = get.nat()+16, get.vector(2), get.contact()
        if parent is None:
            node, p, q = Node(interval, get.blocks(), contact, None, bits), 0, 1
        else:
            p, q = get.signed(), get.nat()+1
            node = Node(interval, parent.blocks, contact, get.sink(), bits)
        try:
            node.verify(parent, depth, p, q)
        except Inconclusive:
            continue
        yield node


def siblings(stream):
    # Keep both extreme valid intervals. Never commit to a first child
    # until a disjoint companion has also been found.
    left = right = next(stream)
    for node in stream:
        if node.interval[1] < left.interval[1]:
            left = node
        if node.interval[0] > right.interval[0]:
            right = node
        if left.interval[1] < right.interval[0]:
            return left, right
    raise Inconclusive()


def select(path):
    if any(bit not in "01" for bit in path):
        raise ValueError("Expected binary path")
    node = next(candidates(None, 0))
    yield node
    for depth, bit in enumerate(path, 1):
        node = siblings(candidates(node, depth))[int(bit)]
        yield node


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", help="Run the impractical exhaustive search for these bits")
    args = parser.parse_args()
    common()
    value, error = anchor()
    print("Common prefix only", decimal((value-error, value+error), 100), flush=True)
    if args.path is not None:
        for depth, node in enumerate(select(args.path)):
            print("Depth", depth, decimal(node.interval, 100+depth), flush=True)
            if node.sink is not None:
                print("Least upward returns", node.blocks.n*node.sink.period, flush=True)
