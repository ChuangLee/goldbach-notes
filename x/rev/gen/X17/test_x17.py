"""Deterministic combinatorial and replay checks. No asymptotic bounds tested."""
import json
from pathlib import Path
import unittest

from comb import certificate, spectrum
from refill import N, pool, refill, reprice

HERE = Path(__file__).parent


class Certificates(unittest.TestCase):
    def test_short_boards(self):
        for length in range(1,9):
            for mask in range(1 << length):
                xs = [j for j in range(length) if (mask>>j)&1]
                counts = spectrum(xs) if xs else {}
                for offsets in ([0],[1,2,3],[-1,2,5],[0,2,3,7]):
                    out = certificate(length, offsets, {j:counts.get(j,0) for j in range(1,length)})
                    self.assertLessEqual(len(xs), out["cap"])
                    if out["cap"] < length:
                        self.assertGreater(out["next_cost"],out["budget"])

    def test_empty_lag_and_missing_lag(self):
        self.assertEqual(certificate(8,[0,1,2],{1:0,2:0})["cap"],3)
        self.assertEqual(certificate(8,[0,1,2],{1:2,2:1})["budget"],10)
        for args in [([],{}),([1,1],{}),([0,1],{}),([0,1],{1:-1}),([0,1],{1:1.2})]:
            with self.assertRaises(ValueError):
                certificate(8,*args)

    def test_replay(self):
        rows = list(pool())
        for method in (refill,reprice):
            result = method(rows, witness=True)
            if method == refill:
                extra = dict(result.pop("extra"))
                weights = {a:0 if p==2 else 1+extra.get(a,0) for a,p,_,_ in rows}
                self.assertTrue(all(weights[a] for a,p,_,_ in rows if p!=2))
            else:
                weights = dict(result.pop("weights"))
            recorded = json.loads((HERE/(method.__name__+".json")).read_text())
            self.assertEqual(json.loads(json.dumps(result)),recorded)
            self.assertEqual(sum(weights.values()),9935)
            self.assertTrue(all(0<=weights[a]<=3 and (p!=2 or weights[a]==0)
                                for a,p,_,_ in rows))
            # Every changing row separately avoids protected d > 1.
            for a,w in weights.items():
                if w != 1:
                    self.assertFalse(any(a%d==0 or (N-a)%d==0 for d in range(2,129)))
            den = result["denominator"]
            self.assertTrue(247*den < 100*result["E2_lower"] <= 100*result["E2_after"] < 476*den)
            b = result["relaxed"]
            self.assertTrue(100*b["previous_min"] < 476*den < 100*b["new_min"])

if __name__ == "__main__":
    unittest.main()
