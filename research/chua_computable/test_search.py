"""Independent arithmetic, local certificate, and path construction checks."""

import json
import unittest
from dataclasses import replace
from fractions import Fraction as Q
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

if __package__:
    from . import search
    from .certificates import Blocks, Contact, Sink, contraction, critical_value, graph
    from .flow import I, Inconclusive, Jet, half
else:
    import search
    from certificates import Blocks, Contact, Sink, contraction, critical_value, graph
    from flow import I, Inconclusive, Jet, half


ROOT = Path(__file__).resolve().parents[2]


class Checks(unittest.TestCase):
    def setUp(self):
        I.precision(96)

    def test_prefix(self):
        lo, hi = search.common()
        beta, error = search.anchor()
        prefix = search.decimal((beta-error, beta+error), 100)
        self.assertIn(prefix+"…", (ROOT/"results/chua-computable/README.md").read_text(encoding="utf-8"))
        self.assertEqual(hi-lo, Q("1e-100"))
        with self.assertRaises(Inconclusive):
            search.decimal((beta-error, beta+error), 101)

    def test_interval_signs(self):
        for a in range(-4, 5):
            for b in (-5, -2, 1, 3):
                x = Q(a, 3)
                y = Q(b, 5)
                for bound, exact in ((I(x)*I(y), x*y), (I(x)/I(y), x/y)):
                    self.assertLessEqual(bound.lo, exact*I.scale)
                    self.assertGreaterEqual(bound.hi, exact*I.scale)
        with self.assertRaises(Inconclusive):
            I(1)/I(-1, 1)

    def test_five_flights_and_jets(self):
        # References rounded from the independent Arb map in chua_interval_map.py.
        I.precision(192)
        point = Jet(".235875625158", x=1), Jet("-.444585854717")
        y, z = half(point, Jet("14.307915571706431", b=1))
        expected = [".24053529135543767", ".76515558401634763", "-.20051795368874767",
                    "-255.23201732756573", "-.43671728332013521", "1.3009121930658392",
                    "-.4414415989141924", "-430.9973033741663"]
        for a, val in zip((y.v, y.x, y.b, y.xx, z.v, z.x, z.b, z.xx), expected):
            self.assertLess((a-Q(val)).mag(), Q("1e-12"))
        with self.assertRaises(Inconclusive):
            half((Jet(0), Jet(0)), Jet(14))

    def test_local_chua_cones(self):
        # Tests only the local signs and the arithmetic budget, not a long orbit.
        I.precision(320)
        path = ROOT/"results/chua-torus-saddle/center.json"
        matrix = json.loads(path.read_text(encoding="utf-8"))["coordinates"]
        v = tuple(Q(s) for row in matrix for s in row)
        y = Q("0.235875625158043140912040625230059612942837582666207256513564763396750886733697039")
        z = Q("-0.444585854716904379973710542697764920842225808536197922790373521078050483110094672")
        r = Q("1e-70")
        local = (y-r, y+r, z-r, z+r)
        blocks = Blocks(10_000_000, 100, (), local, v, Q("1e-12"))
        blocks.geometry(I(*search.common()))
        with self.assertRaises(Inconclusive):
            replace(blocks, n=200).geometry(I(*search.common()))

    def test_nonlinear_graphs(self):
        def f(pair, beta):
            x, y = pair
            return 4*x+beta, y/8+x*x+beta

        radius, h, x = Q(1, 8), Q(1, 4), Q(1, 16)
        bounds = contraction(f, I(0), radius, h)
        for stable in (True, False):
            z = graph(f, I(0), radius, h, bounds, Jet(x, x=1), stable, 16)
            exact = ((0, 0, Q(-1, 3), 0) if stable else
                     (8*x*x/127, 16*x/127, Q(8, 7)+2*x/3*(Q(8, 127)-Q(8, 31)), Q(16, 127)))
            for box, value in zip((z.v, z.x, z.b, z.xx), exact):
                self.assertLessEqual(box.lo, value*I.scale)
                self.assertGreaterEqual(box.hi, value*I.scale)
                self.assertLess((box-value).mag(), Q("1e-6"))

    def test_contact_and_degeneracy(self):
        # Abstract local and excursion maps with exactly quadratic separation.
        def branches(pair, beta, count):
            x, y = pair
            if count == 1:
                return 4*x, y/8
            offset = x-Q(1, 2)
            return y+beta+offset*offset, offset+Q(1, 2)

        c = Contact(1, 2, 10, (0, 0), (1, 0, 0, 1), Q(1), Q(1, 4),
                    Q(1, 2), 0, Q(1, 100), Q(1, 1000))
        c.prove(branches, (-1, 1))
        with self.assertRaises(Inconclusive):
            replace(c, b0=Q(1, 10)).prove(branches, (-1, 1))
        with self.assertRaises(Inconclusive):
            critical_value(lambda x, beta: Jet(x*x, 2*x, 0, 2), 0, 0, Q(1, 8), Q(1, 2))

    def test_sink(self):
        def f(point, beta, count):
            x, y = point
            for _ in range(count):
                x, y = x/4+beta, y/2
            return x, y

        interval = (-Q(1, 1000), Q(1, 1000))
        sink = Sink(1, (0, 0), Q(1, 10), (Q(-4, 3), 0, 0, -2))
        sink.prove(f, interval)
        with self.assertRaises(Inconclusive):
            replace(sink, period=2).prove(f, interval)
        with self.assertRaises(Inconclusive):
            sink.prove(f, (-1, 1))

    def test_tree_order(self):
        stream = (SimpleNamespace(interval=x) for x in [(0, 10), (6, 9), (1, 3)])
        left, right = search.siblings(stream)
        self.assertEqual((left.interval, right.interval), ((1, 3), (6, 9)))
        self.assertEqual(len(list(search.compositions(4, 3))), 15)
        for root in (False, True):
            with patch.object(search.Node, "verify") as verify:
                parent = None if root else SimpleNamespace(blocks=None)
                next(search.candidates(parent, int(not root)))
                verify.assert_called_once()


if __name__ == "__main__":
    unittest.main()
