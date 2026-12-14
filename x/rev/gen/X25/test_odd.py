"""Exact integer checks for X25. Bounds on growing families stay in the research notes."""
from fractions import Fraction as Q
import importlib.util
import itertools
import json
from math import comb, gcd, prod
from pathlib import Path
import unittest

here=Path(__file__).parent


def module(name):
    spec=importlib.util.spec_from_file_location('x25_'+name,here/(name+'.py'))
    out=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(out)
    return out


odd=module('odd')
cut=module('cut')


class Cofactors(unittest.TestCase):
    def test_artifacts(self):
        for m in (odd,cut):
            self.assertEqual(m.report(),json.loads(Path(m.__file__).with_suffix('.json').read_text()))
        self.assertEqual(odd.report()['BV_room'],'29/1000')

    def test_primitive_triangles(self):
        a,b=odd.report()['samples']
        self.assertEqual((a['N'],a['k'],a['same_parity']),(27206,1,[1]))
        self.assertEqual((b['N'],b['k'],b['same_parity']),(10232,3,[0,1,2]))
        for row in (a,b):
            q,r,u=row['q'],row['r'],row['u']
            for i in range(3):
                reverse=odd.triangle(r[::-1],q[::-1])
                self.assertEqual(reverse['u'],[u[0],u[2],u[1]])
                self.assertEqual(odd.numerators(q,r),[v*row['k'] for v in u])
                q,r,u=[x[1:]+x[:1] for x in (q,r,u)]

    def test_cycles_of_length_four(self):
        for e in odd.rect.report()['examples']:
            x,y,v,w=e['vertices']
            a,b,c,d=e['q']
            A,B,C,D=e['r']
            t=odd.cycle(e['N'],[x,v,y,w],[a,C,d,B],[A,c,D,b])
            self.assertEqual(t['k'],e['k'])
            self.assertEqual(len(t['same_parity'])%2,0)

    def test_k_squared(self):
        for k in (1,3,5,7,9,15,27,105,143):
            row=odd.residue(k)
            q,r=row['q'],row['r']
            m=row['modulus']
            self.assertEqual(m,k*k)
            self.assertTrue(all(gcd(p,k)==1 for p in q+r))
            self.assertEqual((prod(q)+prod(r))%m,0)
            for x in odd.numerators(q,r):
                self.assertEqual(gcd(x,m),k)

    def test_invalid(self):
        for bad in (-1,0,2,4,3.0):
            with self.assertRaises(ValueError):
                odd.residue(bad)
        with self.assertRaises(ValueError):
            odd.cycle(27206,[245,879,923],[5,11,17],[29,19,47])
        with self.assertRaises(ValueError):
            odd.cycle(27206,[245,879,245],[7,11,17],[29,19,47])
        with self.assertRaises(ValueError):
            cut.evaluate(27206,[(245,879),(879,245)],1)

    def test_frozen_edges(self):
        tri,changed,mixed=cut.report()['examples']
        self.assertEqual((tri['cut'],tri['maxcut']),('0','2'))
        self.assertEqual((changed['reflection'],changed['removed'],changed['retained']),('-7','-9','2'))
        self.assertEqual((mixed['W'],mixed['cut'],mixed['retained']),('6','6','-12'))
        for e in (tri,changed,mixed):
            self.assertEqual(Q(e['reflection'])-Q(e['removed']),2*Q(e['W'])-4*Q(e['cut']))

    def test_against_product_sum(self):
        for i,k in enumerate((97781,195562),1):
            t=cut.rect.lift([13,19,37,43],261+210*13*19*37*43*k,2)
            N=t['N']
            rows=[]
            for j,(l,r) in enumerate(itertools.product(t['vertices'][:2],t['vertices'][2:])):
                for u,p in ((l,t['q'][j]),(r,t['r'][j])):
                    w=1 if cut.rect.local_mark(N,u,p)=='C' else -Q(3,2)
                    rows.append((u,p,w))
            self.assertEqual(cut.rect.inv.trace(N,rows)['direct'],cut.report()['examples'][i]['reflection'])

    def test_quotient_diagonal(self):
        edges=[(245,879,Q(1)),(879,923,Q(1)),(923,245,Q(1))]
        bands,H=cut.compress(27206,edges)
        self.assertEqual(sum(map(sum,H)),6)
        self.assertEqual(len(bands),3)
        # One retained K2,2 row and its two cofactor bands, with rational weights.
        mixed=cut.report()['examples'][2]
        self.assertEqual(mixed['H'],[['0','6'],['6','0']])
        # Synthetic graph on actual cofactor sizes, for the within-band double count.
        bands,H=cut.compress(27206,[(879,861,Q(3,2))])
        self.assertEqual(len(bands),1)
        self.assertEqual(H,[[3]])

    def test_marginals(self):
        for t in (0,1,2,3,27,98,195,196):
            self.assertEqual(sum(comb(t,j)*cut.local_word(t,j) for j in range(t+1)),1)
            if t:
                for j in range(t):
                    self.assertEqual(cut.local_word(t-1,j),cut.local_word(t,j)+cut.local_word(t,j+1))
        corr=Q(cut.budget()['correlation'])
        self.assertEqual(1+195*corr,0)
        self.assertLess(1+196*corr,0)
        self.assertLess(194*corr,-Q(99,100))
