"""Check the strongest consequence on whole matrices, including different row rules."""
from itertools import combinations,product
import unittest

import higher as h


def subsets(xs):
    return [list(s) for n in range(len(xs)+1) for s in combinations(xs,n)]


def accepts(f,x):
    return any(all(a in x for a in s) for s in f['minimal'])


def binary(names):
    a,b=names
    return [dict(ports=names,minimal=t) for t in ([],[[]],[[a]],[[b]],[[a],[b]],[[a,b]])]


class Higher(unittest.TestCase):
    def test_all_binary_matrices(self):
        rows=['a','b']
        cols=['x','y']
        words=subsets(cols)
        for f in binary(rows)[2:]:
            for g,k in product(binary(cols),repeat=2):
                out=h.substitute(f,dict(a=g,b=k),'across')
                if g==k:
                    self.assertEqual(out,h.exchange(f,g))
                images=[]
                for x,y in product(words,repeat=2):
                    valid=[v for v,w,u in zip(rows,[g,k],[x,y]) if accepts(w,u)]
                    if accepts(f,valid):
                        passed={c for c in cols if accepts(f,[v for v,w in zip(rows,[x,y]) if c in w])}
                        images.append(passed)
                for word in words:
                    self.assertEqual(accepts(out,word),any(z<=set(word) for z in images))

    def test_complete_tables_only(self):
        t=dict(ports=['u','v'],values=[0,1,1,1])
        self.assertEqual(h.convert(t),h.law([['u'],['v']]))
        self.assertEqual(h.infer(dict(t,values=[None,0,None,1])),dict(incomplete=[0,2]))
        self.assertEqual(h.infer(dict(t,values=[0,1,0,0])),dict(nonmonotone=[['u'],['u','v']]))
        for bad in [dict(t,values=[0,1]),dict(t,values=[0,1,1,1.0]),dict(t,ports=['u','u'])]:
            with self.assertRaises(ValueError):
                h.infer(bad)
        for bad in ([1],[['u','u']],[['']],None,['s'],[{}]):
            with self.assertRaises(ValueError):
                h.law(bad)

    def test_fixed_points(self):
        zero=h.law([],['a'])
        one=h.law([[]],['a'])
        for f in (zero,one):
            with self.assertRaises(ValueError):
                h.exchange(f,one)
            self.assertEqual(f,h.fold(f,10**8))
            self.assertEqual(h.evaluate(f,[]),f==one)
        self.assertIsNone(h.report(zero)['rho'])
        self.assertEqual(h.report(one)['rho'],1)
        f=h.law([['x','y'],['x','z']])
        self.assertEqual(h.fold(f,10**12)['minimal'],[['x']])
        self.assertEqual(h.report(f)['always'],['x'])
        for n in [0,True,-1,1.5]:
            with self.assertRaises(ValueError):
                h.fold(f,n)

    def test_repeat(self):
        for n in range(2,8):
            p=list(map(str,range(n)))
            for d in range(1,n+1):
                f=h.law(combinations(p,d))
                rho=h.report(f)['rho']
                self.assertEqual(rho,None if d==n else (n+n-d-1)//(n-d))
                for a,b in product((1,2,3),repeat=2):
                    out=h.fold(h.fold(f,a),b)
                    self.assertEqual(out,h.fold(f,a*b))
                    self.assertEqual(h.report(out)['rho'],None if d==n else (rho+a*b-1)//(a*b))

    def test_shared_names_and_unreachable_columns(self):
        f=h.law([['a','ab']])
        g=h.law([['x']],['x','dead'])
        self.assertEqual(h.width(h.substitute(f,dict(a=g,ab=g))),1)
        self.assertEqual(h.width(h.substitute(f,dict(a=g,ab=g),'fresh')),2)
        different=dict(a=h.law([['bc']]),ab=h.law([['c']]))
        self.assertEqual(h.width(h.substitute(f,different,'fresh')),2)
        with self.assertRaises(ValueError):
            h.substitute(f,different,'across')
        with self.assertRaises(ValueError):
            h.substitute(f,{'a':g})
        with self.assertRaises(ValueError):
            h.evaluate(g,['absent'])
        self.assertEqual(h.exchange(f,g)['ports'],g['ports'])


if __name__=='__main__':
    unittest.main()
