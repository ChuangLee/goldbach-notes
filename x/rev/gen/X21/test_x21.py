"""Replay exact budgets, weighted Gram identities and illustrative finite worlds."""
from fractions import Fraction as F
import importlib.util
from itertools import product
import json
from pathlib import Path
import unittest

_spec = importlib.util.spec_from_file_location('x21_relay', Path(__file__).with_name('relay.py'))
r = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(r)


class Relay(unittest.TestCase):
    def test_check(self):
        self.assertEqual(json.loads(Path(__file__).with_name('check.json').read_text()),r.report())
        b = r.budget()
        self.assertGreater(b['lower'],76980)
        self.assertGreaterEqual(b['forced_energy_min'],127470)
        self.assertLess(r.budget(energy=F(13,100))['lower'],0)
        with self.assertRaises(ValueError):
            r.budget(delta=F(1,400))
        with self.assertRaises(ValueError):
            r.budget(energy=-1)

    def test_local_sieve(self):
        for p in [3,5,7,13,29,59]:
            self.assertGreater(r.local(p),F(1,p))
        self.assertEqual(r.sieve([3,5],1)['minimum'],'1')
        for d in range(2,36):
            self.assertLessEqual(F(r.sieve([3,5,7,11],d)['minimum']),1)

    def test_sparse(self):
        for n in [2,3,11,1000]:
            ex = r.spike(F(1,n))
            self.assertEqual(F(ex['square']),F(1,n-1))
            self.assertEqual(F(ex['excess']),F(1,n))
        with self.assertRaises(ValueError):
            r.spike(F(3,4))

    def test_clipping(self):
        for diffs in product(range(-1,3),repeat=4):
            cells = [(F(1,2),d) for d in diffs]
            for steps in range(6):
                top = sorted([max(d,0) for d in diffs],reverse=True)
                v = r.tail(cells,F(steps,2))
                self.assertEqual(F(v['excess']),F(sum(top[:steps]),2))

    def test_signed_residual(self):
        data = {2:1,3:1,6:1,7:1}
        for basis in ([2,3],[3,2,3,5]):
            out = r.project(data,basis)
            self.assertEqual(out['leakage'],'1/3')
            self.assertEqual(out['dual']['6'],'-1/3')
            self.assertEqual(out['best'],[dict(divisor=6,drop='1/3',after='1')])
        self.assertEqual(r.project(data,[2,3,6])['leakage'],'0')
        self.assertEqual(r.project({2:0},[2])['cost'],'0')
        with self.assertRaises(ValueError):
            r.project(data,[1,2])

    def test_full_intersections(self):
        rows = {w:F(w,37) for w in range(1,61)}
        full = r.project(rows,[2,3,5,6,10,15,30])
        expected = sum(m for w,m in rows.items() if all(w%p for p in (2,3,5)))
        self.assertEqual(F(full['cost']),expected)
        self.assertEqual(full['leakage'],'0')
        self.assertEqual(full['best'],[])
        for w,z in full['dual'].items():
            self.assertEqual(F(z),rows[int(w)] if all(int(w)%p for p in (2,3,5)) else 0)

    def test_rank_vs_refit(self):
        data = {i:F(i+1,7) for i in range(2,32)}
        prediction = r.project(data,[2,3,5],[7,8,9,12])['best']
        self.assertTrue(prediction)
        for item in prediction:
            fresh = r.project(data,[2,3,5,item['divisor']])
            self.assertEqual(item['after'],fresh['cost'])

    def test_interval(self):
        self.assertIsNone(r.interval((3,1)))
        self.assertEqual(r.interval((2,1,0)),({0},{0,1}))
        for v in product(range(4),repeat=3):
            for marks in product((0,1),repeat=3):
                good = all(a>=b for a,b in zip(v,marks)) and (
                    sum(v)-sum(a>0 for a in v) == sum(a>=2 and b for a,b in zip(v,marks)))
                self.assertEqual(good,all(0<=a-b<=1 for a,b in zip(v,marks)))


if __name__=='__main__':
    unittest.main()
