"""Synthetic countermodels only. No search for prime pairs."""
import importlib.util
import json
from fractions import Fraction
from pathlib import Path
import unittest

import cover
from focus import fork
import il

X16 = Path(__file__).resolve().parents[1] / "rev/gen/X16"
spec = importlib.util.spec_from_file_location("x16_bounds", X16/"check.py")
bounds = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bounds)


class Shadows(unittest.TestCase):
    def test_all_proper_subsets_by_deletion(self):
        for k, t in ((5, 0), (5, 1), (7, 3)):
            result = cover.replay(k, floor=t)
            self.assertEqual(len(result["minimal"]), 1)
            self.assertEqual(len(result["minimal"][0]), k+1)
            self.assertNotIn("u", result["minimal"][0])
            self.assertEqual(result["price"]["gap"], 1)
            self.assertEqual(result["price"]["demand"], 2 + (k+2)*t)
            self.assertEqual(result["floor"], t)
            self.assertTrue(result["individually_possible"])
            self.assertFalse(result["flat"]["blocks"])
        with self.assertRaises(ValueError):
            cover.ring(4)

    def test_hitting_suggestions(self):
        self.assertEqual(cover.minimum_views("xyz", ["xy", "yz"]), [["y"], ["x","z"]])
        self.assertEqual(cover.minimum_views("xy", ["xy", ""]), [])

    def test_fractional_stop(self):
        slots, marks, views, labels, _ = cover.ring(5)
        caps = cover.margins(slots, marks, views)
        for j in views:
            for t in (0,1):
                caps[j]["h",t] = sum(s[j] == t for s in slots.values())
        flat = cover.flat_cover(slots, caps, labels)
        self.assertTrue(flat["blocks"])
        self.assertEqual(sum(map(Fraction, flat["shares"].values())), 1)
        self.assertLessEqual(cover.price(slots, caps, labels, ["a","b"])["gap"], 0)
        caps["v"]["g",0] = -1
        with self.assertRaises(ValueError):
            cover.price(slots, caps, labels, ["a","b"])

    def test_crt_recovery(self):
        slots, _, views, labels, _ = cover.ring(5, 1)
        lift = cover.lift(5, 1, True)
        self.assertFalse(lift["complete_to_sqrt"])
        self.assertEqual(8, lift["cases"])
        before = None
        for name, pairs in lift["pairs"].items():
            seen = {}
            for r, (a,b) in pairs.items():
                self.assertEqual(a+b, lift["N"])
                self.assertEqual(slots[r], {j:((b-a)//2)%p - 2 for j,p in lift["views"].items()})
                seen[r] = {q for q,p in lift["labels"].items() if a*b % p == 0}
            caps = cover.margins(slots, seen, views)
            if name == "seed":
                before = caps
            elif name == "flip":
                self.assertEqual(caps, before)
            else:
                self.assertTrue(all(seen.values()))
                self.assertEqual([j for j in views if caps[j] != before[j]], [name])

    def test_inspiration_not_settlement(self):
        rows = list(il.lines([il.D/"pair.il",il.D/"X16.il"]))
        result = fork(il.graph(rows),"67776d")
        self.assertIn("85fddd", {r["id"] for r in result["bets"]})
        self.assertIn("9a0e20", {r["id"] for r in result["dead"]})
        self.assertIn("cf26f4", {r["id"] for r in result["moves"]})

    def test_occupancy_rounding(self):
        for x in (0, 1, 9, 10**30):
            self.assertEqual(bounds.occupancy(x+5, "1/13", 13, 13*x*(x-1)), max(1,x))
        for s in (31, 1000, 10**24):
            self.assertLess(bounds.occupancy(s, "5/12", (s-1)//3, 2*s*s), s)
        with self.assertRaises(ValueError):
            bounds.occupancy(10, 0.5, 7, 10)

    def test_band_split(self):
        sample = json.loads((X16/"bounds.json").read_text())
        result = bounds.check(**sample)
        self.assertEqual(result["merged"], 100)
        self.assertEqual(result["unmarked_at_least"], 40)


if __name__ == "__main__":
    unittest.main()
