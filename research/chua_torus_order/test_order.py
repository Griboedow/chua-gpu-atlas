"""Cross-check the sign recurrence, parity conventions and finite order data."""

import json
import sys
import unittest
from pathlib import Path

from flint import arb as b
from flint import arb_mat as mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chua_word_prediction"))
from model import order
from verify_order import recurrence


def model_ranks(n):
    w = "CRLRRR" + "LR" * (n - 3)
    return {i: r for r, i in enumerate(order(w))}


class OrderTests(unittest.TestCase):
    def test_tail_formula(self):
        for n in range(4, 86):
            r = model_ranks(n)
            self.assertLess(r[4], r[0])
            self.assertTrue(all(r[0] < r[j] < r[2] for j in range(6, 2 * n, 2)))
            self.assertTrue(all(r[1] < r[j] < r[3] for j in range(5, 2 * n, 2)))
            for j in range(7, 2 * n):
                sign = (n - j // 2) % 2
                self.assertTrue(
                    all((r[i] < r[j]) == bool(sign) for i in range(6 - j % 2, j, 2))
                )

    def test_finite_orders(self):
        rows = json.loads(
            (ROOT / "results/chua-torus-diagrams/braids.json").read_text()
        )
        selected = [r for r in rows if 47 <= r["returns"] <= 61]
        self.assertEqual(len(selected), 15)
        for row in selected:
            n = row["returns"]
            ranks = [
                {x: j for j, x in enumerate(row[key])}
                for key in ("even_order", "odd_order")
            ]

            def wrong(i, j, ranks=ranks, n=n):
                return (ranks[i % 2][i] < ranks[j % 2][j]) != bool((n - j // 2) % 2)

            for j in range(7, 2 * n):
                for i in range(6 - j % 2, j, 2):
                    if i >= 6 and j >= 2 * n - 38:
                        self.assertFalse(wrong(i, j))
                    if i == 5 and wrong(i, j):
                        self.assertEqual((n - j // 2) % 2, 0)
                    if i >= 6 and wrong(i, j):
                        self.assertTrue(wrong(i - 1, j - 1))

    def test_signed_recurrence(self):
        data = json.loads((ROOT / "results/chua-torus-order/order.json").read_text())
        with ctx.workdps(40):
            for source, following, sign in (("even", "odd", -1), ("odd", "even", 1)):
                D, E = [
                    mat([[b(v).mid() for v in row] for row in data[name]["matrix"]])
                    for name in (source, following)
                ]
                # Midpoints of interval matrices can lose the sign of the
                # tiny determinant. Set the last entry to impose the known sign.
                det = b(data[source]["mean_determinant"]).mid()
                D[1, 1] = (det + D[0, 1] * D[1, 0]) / D[0, 0]
                out = recurrence(D, D.det(), E, sign)
                v = mat([[1], [2]])
                lhs = -(E * D * v)[0, 0]
                rhs = b(out["A"]) * (-sign) * (D * v)[0, 0] - b(out["B"]) * v[0, 0]
                self.assertTrue(lhs.overlaps(rhs))


if __name__ == "__main__":
    unittest.main()
