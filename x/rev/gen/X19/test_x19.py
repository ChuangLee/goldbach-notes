"""Finite symbolic checks. These do not estimate any prime-pair sum."""
from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from layers import box_budget, budget, enclose, hinge, reference, report, row, tail_powers


class X19(unittest.TestCase):
    def test_folds_and_central_parity(self):
        for logs in ([2], [2, 3], [2, 3, 4], [2, 3, 7, 20], [2, 5, 6, 7],
                     [1, 2, 3, 4, 8], [1]*6, [1]*5+[3], [1, 2, 3, 4, 5, 6, 7, 8]):
            w = row(logs)["weight"]
            for d in (F(-1), F(1), F(7, 3), F(sum(logs))):
                s = (-1)**len(logs)
                self.assertEqual(hinge(logs, d) - s*hinge(logs, sum(logs)-d),
                                 logs[0] if len(logs) == 1 else 0)
            self.assertEqual(row([F(t, 3) for t in logs])["weight"], w/3)

    def test_positive_support_and_sign_change(self):
        self.assertEqual(row([2, 3, 7, 20])["weight"], 0)
        self.assertEqual(row([1, 2, 3, 4])["weight"], -2)
        self.assertEqual(row([1]*6)["witness"], [2, 2])
        self.assertEqual(row([1]*5+[3])["weight"], -2)
        self.assertGreater(row([10, 11, 12, 13, 14, 15])["weight"], 0)

    def test_deleting_prime_rows_and_fake_sources(self):
        rows = [[3], [1, 2], [1, 2, 3], [1, 2, 3, 4]]
        def sums(data):
            signed = ordinary = even = F(0)
            for t in data:
                x = hinge(t, F(4, 3))
                signed += (-1)**len(t) * x
                ordinary += x
                if len(t) % 2 == 0:
                    even += x
            self.assertEqual(signed, 2*even - ordinary)
            return ordinary, even
        self.assertNotEqual(sums(rows)[0], sums(rows[1:])[0])
        self.assertEqual(sums(rows)[1], sums(rows[1:])[1])
        # Model 1 doubles all even layers, model 2 only adds 1/2 to layer six.
        a, _ = reference(2)
        self.assertGreater(a, F(1, 8))
        self.assertLess(F(1, 2) - a - reference(4)[0], F(1, 8))
        self.assertGreater(reference(6)[0], 0)

    def test_reference_and_margin(self):
        self.assertEqual(enclose(reference(2)), [69314718, 69314719])
        self.assertEqual(enclose(reference(4)), [-23863874, -23863873])
        self.assertEqual(enclose(reference(6)), [5179848, 5179849])
        self.assertLess(reference(8)[1], 0)
        self.assertEqual(budget()["conditional_G_over_SX_floor"], 2272253)
        self.assertFalse(budget("1/6", "1/6")["positive_margin"])

    def test_capacity_and_sign_contrast(self):
        d = box_budget()
        self.assertTrue(d["six_only_breaches_cap"] and d["mixed_within_cap"])
        self.assertLess(d["positive_reference_ceiling"], 5240900)
        self.assertGreater(d["conditional_G_over_SX_floor"], 100000)
        self.assertEqual(d["mixed_six"], [392047535, 392047536])
        for p, q in [(1, 2), (2, 1), (1, 1), (0, 2), (1, 0)]:
            for a, b in [(4, 0), (0, 4), (3, 3), (1, 2)]:
                self.assertLessEqual(a*p - b*q, 4*max(0, p-q) + min(p,q)*max(0, a-b))

    def test_exponents_and_guards(self):
        self.assertEqual(tail_powers(), dict(K=F(1, 100), h_over_L=F(1, 200),
                                              a_over_h=F(6, 25)))
        for call, args in [(tail_powers, ("1/2", "3/100")), (reference, (3,)),
                           (row, ([],)), (row, ([1, 0],)), (budget, (0.1,))]:
            with self.assertRaises(ValueError):
                call(*args)

    def test_replay(self):
        expected = json.loads(Path(__file__).with_name("check.json").read_text())
        self.assertEqual(json.loads(json.dumps(report(), default=str)), expected)
