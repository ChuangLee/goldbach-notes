"""Checks of algebra and book-keeping only. No Goldbach sampling."""
import importlib.util
import itertools
from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path
import unittest

here = Path(__file__).parent
spec = importlib.util.spec_from_file_location('x22_mirror',here/'mirror.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
s = m.sieve


class Shell(unittest.TestCase):
    def test_constants(self):
        b = s.budget()
        self.assertEqual(json.loads((here/'check.json').read_text()),b)
        self.assertGreater(b['goldbach_lower'],62860)
        self.assertLess(s.budget(Q(98,100))['goldbach_lower'],0)
        self.assertGreater(b['composite_margin_lower'],99810)
        self.assertGreater(b['forced_layer_lower'],200)
        with self.assertRaises(ValueError):
            s.budget(Q(101,100))

    def test_direct_mark(self):
        keys = set()
        for i,j in itertools.product(range(1,21),range(1,9)):
            factors = [2]*i+[5]*j+[101,101,1009]
            n = prod(factors)
            N = 2*n
            result = s.marks(N,factors)
            for q in set(factors):
                w = list(factors)
                w.remove(q)
                r = min(w)
                if q**8<=N or q**200>N**99:
                    continue
                key = ('H' if r>=q else 'C' if q*q*r**12>N else
                       'B' if q*q*r**24>N else 'outside')
                keys.add(key)
                self.assertEqual(result[key].count(q),1)
            self.assertEqual(sum(map(len,result.values())),
                             sum(q**8>N and q**200<=N**99 for q in set(factors)))
        self.assertEqual(keys,{'C','B','outside'})

    def test_endpoints(self):
        self.assertEqual(s.marks(2*125,[5,5,5])['H'],[5])
        self.assertNotIn(5,s.marks(5**8+1,[5]*7+[2])['H'])
        with self.assertRaises(ValueError):
            s.marks(40,[4,5])
        # Exact boundary q^2 * r^12 = N belongs to B.
        factors = [2]*11+[7,7]
        self.assertEqual(s.marks(7**2*2**12,factors)['B'],[7])
        self.assertEqual(s.composite_pair(90,35)['V'],1)
        self.assertEqual(s.composite_pair(90,37)['V'],0)

    def test_paired(self):
        rows = [[1,3,7,3,1,7],[2,4,3,1,5,3],[0,0,1,0,0,1]]
        v = s.compare(rows)
        self.assertEqual(v['positive_pair_excess'],str(Q(39,21)))
        self.assertEqual(v['core_over_buffer'],'6/7')
        self.assertEqual(Q(v['H_excess'])-Q(v['C_deficit']),Q(v['K6_bias']))
        with self.assertRaises(ValueError):
            s.compare(rows+[[0,0,1,1,0,0]])

    def test_signed_block_bound(self):
        for h,c,x,y in itertools.product(map(Q,range(5)),repeat=4):
            t = c+Q(6,5)*h
            if not t:
                continue
            rhs = (max(0,c*x-Q(6,5)*h*y)+h*c/5+Q(6,5)*h*(x+y-h-c))/t
            self.assertLessEqual(x-h,rhs)


class Mirror(unittest.TestCase):
    def test_budget(self):
        out = m.bounds()
        self.assertEqual(json.loads((here/'mirror.json').read_text()),out)
        self.assertLess(out['upper']['raw'],1258000)
        self.assertLess(out['upper']['balanced'],3340000)
        with self.assertRaises(ValueError):
            m.bounds(k=24,s=11)
        b = [m.bounds(2*h,h,h**h)['upper']['balanced'] for h in (12,14,16)]
        self.assertTrue(b[0]>b[1]>b[2])

    def test_cutoffs(self):
        for a,b,e,f in itertools.product((1,2,3,4,7,9),repeat=4):
            self.assertEqual(m.power_le(a,e,b,f),a**e<=b**f)
        self.assertFalse(any(m.mark(1000,[2,3,7]).values()))
        self.assertEqual(m.mark(1000,[991],8,6,10)['P'],1)
        self.assertEqual(m.mark(1000,[29,31],8,6,10)['E'],1)
        self.assertEqual(m.mark(1000,[7,7,17],8,6,10)['H'],1)
        self.assertEqual(m.mark(1000,[2,7,7,7],8,6,10)['C'],1)
        self.assertEqual(m.mark(1000,[2,7,7,7],8,6,10)['B'],0)

    def test_formal_rows(self):
        for bits in itertools.product(range(3),repeat=2):
            rows = [(2,False,True,True,True)]
            rows.extend((q,True,True,v==2,v>=1) for q,v in zip((7,11),bits))
            a = m.profile(500,rows)
            self.assertEqual(a['P']-a['C'],a['Z']-a['K']-a['E'])
            self.assertEqual(a['B'],bits.count(1))
            self.assertEqual(a['C'],bits.count(2))
        with self.assertRaises(ValueError):
            m.profile(500,[(2,False,True,True,True),(7,True,True,True,True)])

    def test_polarization(self):
        for p in itertools.product([0,1],repeat=4):
            for f in itertools.product((-2,0,1),repeat=4):
                a,b = m.polarization(p,f,Q(7,3),Q(2,7))
                self.assertEqual(a,b)

    def test_parity(self):
        self.assertEqual(m.parity_pair((1,0),(1,0)),0)
        for a,b,c,d in itertools.product(range(4),repeat=4):
            val = m.parity_pair((a,b),(c,d))
            self.assertEqual(val,(a+b)*(c+d)-(a-b)*(c-d))
            self.assertEqual(val,m.parity_pair((a,0),(c,d))+m.parity_pair((0,b),(c,d)))
            self.assertGreaterEqual(val,0)


inv_spec = importlib.util.spec_from_file_location('x22_inv',here/'inverse.py')
inv = importlib.util.module_from_spec(inv_spec)
inv_spec.loader.exec_module(inv)


class Joint(unittest.TestCase):
    def test_trace_with_overlap(self):
        rows = json.loads((here/'example.json').read_text())
        result = inv.trace(1504,rows)
        self.assertEqual(result['trace'],'-1')
        self.assertEqual(result['cycles'],[[39,77,5,17,'-3'],[39,119,5,11,'2']])
        with self.assertRaises(ValueError):
            inv.trace(1504,rows+rows)

    def test_inverse_and_wrap(self):
        self.assertEqual(inv.recover(1504,39,119),(5,11))
        self.assertEqual(inv.recover(1504,119,39),(11,5))
        self.assertIsNone(inv.recover(1504,77,119))
        with self.assertRaises(ValueError):
            inv.recover(100,10,19)
        from math import gcd
        for u,v in itertools.permutations(range(11,31),2):
            expected = [(q,r) for q in range(1,v) for r in range(1,u)
                        if u*q+v*r==100 and gcd(u*v,100)==1 and gcd(u,v)==1]
            self.assertEqual(inv.recover(100,u,v),expected[0] if expected else None)

    def test_actual_labels(self):
        a,b = [3,5,7,1009],[11,13,17,1013]
        N = prod(a)+prod(b)
        left,right = inv.labels(N,a),inv.labels(N,b)
        self.assertEqual([q for u,q,t in left],[5,7])
        self.assertEqual([q for u,q,t in right],[13,17,1013])
        self.assertEqual(inv.trace(N,inv.weight(left+right))['trace'],'12')
        with self.assertRaises(ValueError):
            inv.weight(left+right,True)
        l,r = ([(u,q) for u,q,_ in side] for side in (left,right))
        with self.assertRaises(ValueError):
            inv.rectangles(N,l,r)
        r = r[:2]
        self.assertEqual(inv.rectangles(N,l,r),dict(edges=4,cycles=1,repeated=1))
        self.assertEqual(inv.rectangles(N,l[:1],r)['cycles'],0)
        with self.assertRaises(ValueError):
            inv.rectangles(N,l,l)

    def test_center_before_pairing(self):
        slots = [(39,5,'C'),(77,17,'B'),(119,11,'C')]
        rows = inv.weight(slots,True)
        self.assertEqual(sum(r[2] for r in rows),0)
        self.assertEqual(inv.trace(1504,rows)['trace'],'-2')
