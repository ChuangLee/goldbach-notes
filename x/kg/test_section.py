"""Direct finite checks of shared replacements and public probes."""
from copy import deepcopy
from itertools import combinations,product
import unittest

import congruent
import exchange
import induce
import section


class Section(unittest.TestCase):
    def test_all_small_quotas(self):
        for a,b,c in product(range(1,4),repeat=3):
            for n in range(a+b+c+1):
                m=min(a,n)
                k=min(n-m,b)
                doc=dict(fixed={'l':2,'r':0},cells=[['y','u',['l'],a,m],
                      ['z','u',['r'],b,k],['q','u',[],c,n-m-k]],cross=[])
                actual={(2+i,j) for i in range(a+1) for j in range(b+1) if 0<=n-i-j<=c}
                t=section.solve(doc,dict(to={'l':2+a,'r':b}))
                self.assertTrue(section.verify(doc,t))
                if n>c:
                    self.assertNotIn((2,0),actual)
                    self.assertEqual(t['status'],'forced')
                    continue
                self.assertEqual(t['status'],'box' if n>=a+b else 'partial')
                h=t['high']
                self.assertEqual(h['l']-2+h['r'],min(n,a+b))
                for l in range(2,h['l']+1):
                    for r in range(h['r']+1):
                        self.assertIn((l,r),actual)
                        sel=section.replay(doc,t,dict(l=l,r=r))['selected']
                        self.assertEqual(sum(sel.values()),n)
                        self.assertEqual((2+sel.get('y',0),sel.get('z',0)),(l,r))

    def test_nonprivate_and_self(self):
        doc=dict(fixed={'t':0},cells=[['y','u',[],1,1],['z','u',[],1,0]],cross=[['y','y','t']])
        p=section.solve(doc)
        self.assertEqual(p['status'],'box')
        self.assertEqual(p['actual'],{'t':1})
        self.assertEqual(section.replay(doc,p,{})['selected'],{'z':1})
        for at in [{'t':-1},{'t':2},{'t':False},{'other':0}]:
            with self.assertRaises(ValueError):
                section.replay(doc,p,at)
        bad=deepcopy(p)
        bad['words']['t']*=2
        with self.assertRaises(ValueError):
            section.verify(doc,bad)
        coupled=dict(doc,cross=[['y','z','t']])
        with self.assertRaises(ValueError):
            section.verify(coupled,p)
        for bad in [dict(doc,cross=[['u','y','t']]),dict(doc,cross=[1]),
                    dict(doc,cells=None),dict(doc,cells=doc['cells']*2)]:
            with self.assertRaises(ValueError):
                section.solve(bad)

    def test_shared_column(self):
        cells=[['a','p',['x','y'],1,1,1],['b','p',['x','y'],1,0,0]]
        self.assertEqual(exchange.solve(cells)['status'],'private-cut')
        p=exchange.solve(cells,{'method':'words'})
        self.assertEqual(exchange.report(cells,p['edits']),[{'p':1},{'x':1,'y':1},0])
        pin=exchange.solve([cells[0]])
        self.assertEqual(pin['lower'],1)

    def test_overlapping_probes(self):
        words=[[],['v'],['v','w'],['u','v','w'],['w'],['v','w']]
        for n in range(7):
            q=dict(classes={'a':n},cells=[['a',w,1] for w in words],order=['v','w','u'])
            got=congruent.certify(q)
            brute=[min(sum(bool(set(w)&set(q['order'][:k])) for w in group)
                       for group in combinations(words,n)) for k in (1,2,3)]
            self.assertEqual(got['guaranteed'],brute)
        with self.assertRaises(ValueError):
            congruent.certify(dict(q,classes={'a':7}))

    def test_no_suffix_query(self):
        s=dict(range=[0,300,2,0],minimum=5,upper=list(range(32)),lower=list(range(16)))
        w=['support',32,16]
        v=induce.predict(w,s)
        junk=['hidden labels',None]
        self.assertEqual(v,induce.predict(w,dict(s,upper=s['upper']+junk,lower=s['lower']+junk)))
        self.assertEqual(v['cost']['addresses'],48)
        with self.assertRaises(ValueError):
            induce.predict(w,dict(s,upper=s['upper'][:-1]))


if __name__=='__main__':
    unittest.main()
