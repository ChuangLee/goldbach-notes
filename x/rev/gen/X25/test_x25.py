"""Replay finite statements. No sampling of the asymptotic counting claims."""
import importlib.util
import itertools
from math import gcd
import json
from pathlib import Path
import unittest

here=Path(__file__).parent
spec=importlib.util.spec_from_file_location('rectangle25',here/'rectangle.py')
r=importlib.util.module_from_spec(spec)
spec.loader.exec_module(r)


class Structure(unittest.TestCase):
    def test_artifact(self):
        data=json.loads((here/'check.json').read_text())
        self.assertEqual(data,r.report())
        self.assertEqual([x['k'] for x in data['examples']],[0,0,2])
        self.assertEqual(data['budget']['negative_patterns'],40)
        self.assertEqual(len(data['matching']),2)

    def test_signed_lift(self):
        q=[13,19,37,43]
        rows=[r.inspect(**r.lift(q,v,2)) for v in (261,8069393648031)]
        for row in rows:
            self.assertEqual(row['kind'],'crossed')
            self.assertEqual(row['S'],56)
            self.assertEqual(len(set(row['slots'])),4)
            self.assertEqual(r.inspect(**r.fixed_sum(row['N'],q,0)),row)
        self.assertEqual(rows[1]['words'],['CC','CC','BC','BB'])
        self.assertEqual(rows[1]['cycle_sign'],-1)
        self.assertEqual(rows[1]['N'],451886044290698)

    def test_single_slot(self):
        x,y=3*5*7*1009,11*13*17*1013
        t=r.inspect(x+y,[x//5,x//7,y//13,y//17],[5,5,7,7],[13,17,13,17])
        self.assertEqual(t['kind'],'single')
        self.assertEqual(t['slots'],[x]*4)

    def test_orientations(self):
        for row in r.report()['examples']:
            u,v=row['vertices'][:2],row['vertices'][2:]
            for rows,cols in itertools.product([(0,1),(1,0)],repeat=2):
                indices=[2*i+j for i in rows for j in cols]
                ans=r.inspect(row['N'],[u[i] for i in rows]+[v[j] for j in cols],
                              [row['q'][k] for k in indices],[row['r'][k] for k in indices])
                self.assertEqual(ans['kind'],row['kind'])
                self.assertEqual(ans['cycle_sign'],row['cycle_sign'])
                self.assertEqual(ans['k'],row['k']*(1 if rows==cols else -1))
            ix=[0,2,1,3]
            tr=r.inspect(row['N'],v+u,[row['r'][i] for i in ix],[row['q'][i] for i in ix])
            self.assertEqual(tr['slots'],[row['N']-row['slots'][i] for i in ix])
            if not row['k']:
                self.assertEqual(tr['h'],-row['h'])

    def test_single_parameter(self):
        q=[13,19,37,43]
        a,b,c,d=q
        N=451886044290698
        for j in (-3,-1,0,1,4):
            t=r.fixed_sum(N,q,j)
            self.assertEqual(t['N'],N)
            self.assertEqual([v-w for v,w in zip(r.fixed_sum(N,q,j+1)['vertices'],t['vertices'])],
                             [c*d,a*b,-a*c,-b*d])

    def test_congruence_of_minors(self):
        for q,rgt in [([7,11,13,31],[29,17,41,23]),([5,11,13,19],[7,11,13,17])]:
            det,nums=r.minors(q,rgt)
            self.assertTrue(all(x%2==0 for x in nums))
            if q[0]==5:
                self.assertEqual(gcd(*nums)%3,0)
            for row in r.matrices(q,rgt):
                self.assertEqual(sum(a*b for a,b in zip(row,nums)),det)

    def test_wrong_edges(self):
        case=r.lift([13,19,37,43],261,2)
        case['vertices'][2]+=1
        with self.assertRaises(ValueError):
            r.inspect(**case)
        with self.assertRaises(ValueError):
            r.primitive([13,19,37,43],[43,37,19,13])
        with self.assertRaises(ValueError):
            r.lift([13,19,37,41],261,2)
        with self.assertRaises(ValueError):
            r.inspect(**r.lift([13,19,37,43],262,2))

    def test_inverse_progressions(self):
        # The two step sizes can differ. The quotient modulus need not be prime.
        for m in (15,28,63):
            for d,e in ((11,13),(13,1),(1,11)):
                W=2*m+5
                for a,b in ((0,1),(2,0)):
                    x=[i for i in range(1,W+1) if i%d==a%d]
                    y=[i for i in range(1,W+1) if i%e==b%e]
                    k=2*m+1
                    xx=[i*pow(d,-1,m)%m for i in x]
                    yy=[i*pow(e,-1,m)%m for i in y]
                    self.assertTrue(all((v-u)%m==1 for seq in (xx,yy) for u,v in zip(seq,seq[1:])))
                    self.assertEqual(sum((i*j-k)%m==0 for i in x for j in y),
                                     sum((i*j-k*pow(d*e,-1,m))%m==0 for i in xx for j in yy))
