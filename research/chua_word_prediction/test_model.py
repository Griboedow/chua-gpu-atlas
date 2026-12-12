"""Small exact regression tests and independent failure controls.

Run from this directory with python -m unittest -v test_model.
"""

import csv
import hashlib
import json
import os
import unittest
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"

from audit_words import audit
from enclose import certify
from flint import ctx
from lift import solve
from model import BASES, blocks, cases, forecast
from quadratic_words import admissible, periods_for_peaks
from torus import action, recognize
from verify import check

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results" / "chua-word-prediction"


def perm(word, n):
    labels = list(range(n))
    for k in word:
        i = abs(k) - 1
        labels[i], labels[i + 1] = labels[i + 1], labels[i]
    return labels


class TestWordPrediction(unittest.TestCase):
    def test_exact_words(self):
        data = audit(12)
        self.assertEqual((data["total"], data["valid"]), (4095, 380))
        self.assertFalse(admissible("CRR"))
        self.assertEqual(periods_for_peaks(25, 5), (5, 10))
        self.assertEqual(periods_for_peaks(20, 5), (8,))

    def test_two_identities(self):
        for m in range(101):
            n = m + 3
            word = "CRLRRR" + "LR" * m
            self.assertTrue(admissible(word))
            a, b = blocks(word)
            self.assertEqual(a, list(range(1, 1 + (n - 1) // 2)))
            self.assertEqual(perm(b, n), list(range(n - 1, -1, -1)))
            self.assertEqual(len(b), n * (n - 1) // 2)
            a, b = blocks("CRL" + "R" * (2 * n - 3))
            self.assertEqual(perm(a, n), list(range(n - 2, -1, -1)) + [n - 1])
            self.assertEqual(perm(b, n), list(range(n - 1, -1, -1)))
            a, b = blocks("CRL" + "R" * (2 * n - 2))
            self.assertEqual(a, [-i for i in b])
            self.assertEqual(
                perm(a + list(range(n, 0, -1)), 2 * n + 1), list(range(2 * n, -1, -1))
            )

    def test_braid_action(self):
        self.assertEqual(action([1, 2, 1], 3), action([2, 1, 2], 3))
        self.assertEqual(action([1, 2, -2, -1], 3), action([], 3))
        self.assertEqual(recognize([1, 2] * 5), "T(3,5)")
        self.assertEqual(recognize([1] + [-1, -2] * 5 + [-1]), "T(3,-5)")
        self.assertIsNone(recognize([1, -2] * 2))

    def test_archived_inputs(self):
        with (RESULTS / "predictions.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(
            [(r["word"], r["chart"]) for r in rows],
            [(w, c) for w in cases() for c in BASES],
        )
        self.assertEqual(len({r["beta"] for r in rows}), 387)
        plans = [forecast(r["word"], r["chart"]) for r in rows]
        payload = "".join(json.dumps(p, separators=(",", ":")) + "\n" for p in plans)
        self.assertEqual(
            hashlib.sha256(payload.encode()).hexdigest(),
            "844eff4a3288c7ac325f598d4e8ae43e55cf5da3b776fdb4a917b7f3d50c2c57",
        )
        for r, p in zip(rows, plans):
            self.assertEqual(r["comparison"], "agree")
            self.assertEqual(r["interval"], "passed")
            self.assertEqual(int(r["peaks"]), p["peaks"])
            self.assertEqual(r["knot"], r["orbit_1"])
            self.assertEqual(r["knot"], r["orbit_2"])
            if p["knot"]:
                self.assertEqual(p["knot"], r["knot"])

    def test_invalid_claims(self):
        row = solve("CRL", "S08")
        check(row, "S08", "CRL")
        with self.assertRaises(AssertionError):
            check(row, "E05", "CRL")
        with self.assertRaises(AssertionError):
            check(dict(row, period="100"), "S08", "CRL")
        with self.assertRaises(AssertionError):
            check(dict(row, inv=1), "S08", "CRL")

    def test_displayed_parameters(self):
        with (RESULTS / "pair-55.csv").open() as stream:
            pair = list(csv.DictReader(stream))
        self.assertEqual(len(pair), 2)
        for record, beta in zip(pair, ["14.306359368191", "14.307905795070"]):
            row = solve(record["word"], record["chart"])
            ctx.dps = 125
            root = {
                "beta": beta,
                "times": row["t"],
                "starts_yz": [x[1:] for x in row["states"]],
            }
            proof = certify(
                {"code": row["regions"][::2], "symmetric": False},
                root,
                qr="1e-62",
                br="1e-85",
            )
            self.assertEqual(proof["full_period_x_maxima"], 55)
            self.assertEqual(proof["upward_returns"], 11)
