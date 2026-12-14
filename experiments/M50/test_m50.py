import math
import unittest
from fractions import Fraction as Q

from ring import experiment, read, sieve
from layers import reference, raw_counts, singular, Tagged, entropy, probes
from shadow import forge, moments, laguerre, btrans, stencil, binary_js


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.A = reference(28, bins=512)

    def test_erase(self):
        self.assertEqual(read([2,5,2]), read([6,1,1]))
        self.assertEqual(read([6,5,3])['triangles'], 1)
        self.assertTrue(read([2,5,2])['bipartite'])
        n = 65536
        out = experiment(n, sieve(n))
        g = out['graphs']
        self.assertEqual(g['prime']['triangles'],747)
        self.assertEqual(g['prime_even']['components'],[34,30])
        self.assertTrue(g['prime_odd']['bipartite'])
        self.assertEqual(out['centered_U_signed'], [8612,-8612])

    def test_source(self):
        for n in (1024, 2310, 15376, 65536):
            tag = Tagged(18)
            C, hits, gold = raw_counts(n, 12, tag)
            p = sieve(n)
            z = singular(n)*n/12
            expected = [[0]*13 for _ in range(12)]
            marks = [[0.]*19 for _ in range(18)]
            G = 0.
            for a in range(n//4+1,n//3+1):
                if not p[a]:
                    continue
                b = n-a
                weight = math.log(a)*math.log(b)
                if p[b]:
                    G += weight
                    continue
                divs = [d for d in range(2,math.isqrt(b)+1) if p[d] and b%d==0]
                if any(b%(d*d)==0 for d in divs):
                    continue
                left = b//math.prod(divs)
                fac = divs + ([left] if left != 1 else [])
                for u in range(3,13):
                    if min(fac)**u > n:
                        expected[len(fac)][u] += 1
                for q in fac:
                    if q**4 < n < q**5:
                        for v in range(2,19):
                            if min(set(fac)-{q})**v*q > n:
                                marks[len(fac)-1][v] += weight
            self.assertEqual(hits,expected)
            self.assertAlmostEqual(gold,G/z)
            for row1,row2 in zip(marks, tag.table):
                for a,b in zip(row1,row2):
                    self.assertAlmostEqual(a,b,places=7)

    def test_reference(self):
        for u in range(3,27):
            self.assertAlmostEqual(self.A[2][u], math.log(u-1), places=10)
            self.assertGreater(min(moments(self.A,u)),-1e-10)
        self.assertAlmostEqual(sum(self.A[k][8] for k in range(1,8)),4.49167587)
        self.assertAlmostEqual(moments(self.A,5)[0],0.004910925648,places=10)

    def test_laguerre_exact(self):
        # The jth finite difference of a random prefix, after removing e^-a.
        for j in range(1,26):
            coeff = [-sum((-1)**(j-r)*math.comb(j,r) for r in range(i+1))
                     * Q(1,math.factorial(i)) for i in range(j)]
            self.assertEqual(coeff,stencil(j+1))

    def test_borel(self):
        for a in (.01, 2., 10.):
            for z in (2., -2., 1+2j):
                series = (1+a)/z - 1/z**2 + sum(
                    (-1)**k*math.exp(-a)*laguerre(k-2,a)/z**(k+1)
                    for k in range(2,70))
                self.assertLess(abs(series-btrans(a,z)),2e-12)

    def test_tree(self):
        from pathlib import Path
        import json
        root = Path(__file__).resolve().parents[2]
        records = (root/'x/rev/cuts.jsonl').read_text().splitlines()
        def paths(r):
            return {frozenset(c[1]) for c in map(json.loads,records) if c[0] == r}
        new = {frozenset(row.split()) for row in (
            'MNrate MNthree', 'MNrate MNband', 'MNloose MNshift MNthree MNtransfer')}
        self.assertEqual(paths(19),paths(18) | new)
        self.assertEqual(paths(19) - paths(18),new)

    def test_sieve_gap(self):
        for a in (.001,.1,2.,10.):
            table=forge(self.A, a, 28)
            self.assertGreater(table['extra_18'],6*moments(self.A,6)[0])
            self.assertTrue(all(r['shadow']==r['ordinary'] for r in table['grid'] if r['u'] >= 6))
            self.assertTrue(all(0<m<2 for m in table['m']))
        self.assertEqual(forge(self.A,2,28)['entropy23'],1)
        self.assertIsNone(entropy(0,0))
        self.assertEqual(entropy(2,0),0)

    def test_integer_bins(self):
        for n in (1024, 30030, 65536, 1048576):
            tag = Tagged(18)
            C, hits, gold = raw_counts(n, 24, tag)
            out = probes(C,tag,n,24)
            total = sum(row[18] for row in tag.table)/(singular(n)*n/12)
            self.assertAlmostEqual(total,out['semiprime_mass']+4*out['mass']*(out['single_bit'] or 0),6)
            for k,record in out['minimum_bins_3_to_24'].items():
                value = 0
                for u in range(3,25):
                    value = record.get(u,value)
                    self.assertAlmostEqual(C[k][u],value,8)

    def test_binary_channel(self):
        for a in (.01,.25,2.,10.,32.):
            table = forge(self.A,a,28)
            bit = table['single_bit']
            self.assertGreater(bit['JS_floor_nats'],table['JS_floor_nats'])
            self.assertGreater(bit['old'],bit['repaired_max'])
        self.assertAlmostEqual(binary_js(.8,.3), math.log(2)*(entropy(.55,.45)-
                                (entropy(.8,.2)+entropy(.3,.7))/2))


if __name__ == '__main__':
    unittest.main()
