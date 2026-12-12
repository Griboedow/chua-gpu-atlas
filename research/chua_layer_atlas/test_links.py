"""Regression tests for the joint diagram, including a separate unrefined seed."""

import json
import unittest

from link_diagram import Circuit, project, ribbon
from links import RESULTS, convert, inputs, reduce_link, span


class JointDiagram(unittest.TestCase):
    def test_symmetry_breaking_probe(self):
        # The input is a float seed from the first exploratory S01 search.
        path = RESULTS / "chua-link-search" / "daughters" / "S01-probe.json"
        records = json.loads(path.read_text(encoding="utf-8"))["rows"]
        q = next(r for r in records if r["amplitude"] == 0.003)
        beta = str(q["beta"])
        self.assertEqual(beta, "14.259827125466634")
        src = dict(q["cycle"], regions=q["regions"], beta=beta, id="S01")
        rows = [convert(src, Circuit(), s) for s in (1, -1)]
        d = project(rows)
        self.assertEqual(d["linking"], [[0, 0], [0, 0]])
        self.assertEqual(ribbon(d)["grids"], 30)
        self.assertEqual(span(reduce_link(d)), 76)
        self.assertEqual(4 + sum(span(reduce_link(k)) for k in d["knots"]), 52)

    def test_single_and_duplicate(self):
        rows, params = inputs(RESULTS, "S08-S11")
        one = project(rows[:1], params)
        self.assertEqual(reduce_link(one).size(), 0)
        with self.assertRaisesRegex(AssertionError, "duplicate orbit"):
            project([rows[0], rows[0]], params)

    def test_different_beta(self):
        rows, params = inputs(RESULTS, "S08-S11")
        rows[0]["beta"] = "14"
        with self.assertRaises(AssertionError):
            project(rows, params)


if __name__ == "__main__":
    unittest.main()
