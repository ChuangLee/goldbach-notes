from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import random
import subprocess
import sys
import unittest

import weigh


def at(terms,v,w,n):
    return sum(Fraction(c) for c,a,b in terms
               if all(v&(1<<(n-i-1)) for i in a) and all(w&(1<<(n-j-1)) for j in b))


class Weigh(unittest.TestCase):
    def test_derivatives_and_projection(self):
        rng = random.Random(62)
        n = 3
        states = range(1<<n)
        def sites():
            return [i for i in range(n) if rng.randrange(2)]
        for _ in range(35):
            terms = [[rng.randrange(-5,6),sites(),sites()] for _ in range(7)]
            w = {format(v,'03b'):str(Fraction(rng.randrange(4),3)) for v in states}
            allow = sites()
            out = weigh.solve(dict(n=n,terms=terms,weights=w,allow=allow),True)
            f = {(v,r):Fraction(w[format(v,'03b')])*at(terms,v,r,n)
                 for v,r in product(states,repeat=2)}
            bad = []
            for i,t in enumerate([4,2,1]):
                if any(f[v,r]-f[v^t,r]!=f[v,r^t]-f[v^t,r^t] for v,r in f):
                    bad.append(i)
            self.assertEqual(out['check']['collisions'],bad)
            self.assertEqual(out['check']['valid'],set(bad)<=set(allow))
            self.assertTrue(all(not set(l)&set(r) for _,l,r in out['reduced']))
            for (v,r),value in f.items():
                self.assertEqual(at(out['product'],v,r,n),value)
                if v|r==7:
                    self.assertEqual(at(out['reduced'],v,r,n),value)
            for ray in out['rays']:
                check = weigh.solve(dict(n=n,terms=terms,weights=ray['states'],allow=allow))
                self.assertTrue(check['check']['valid'])
                self.assertEqual(max(map(Fraction,ray['states'].values())),1)

    def test_proportions_and_conflict(self):
        t = [[1,[],[0]],[1,[0],[0]]]
        out = weigh.solve(dict(n=1,terms=t,totals={'0':-1,'1':5},weights={'0':1,'1':'1/2'}))
        self.assertEqual(out['rays'],[dict(states={'0':1,'1':'1/2'},sum='3/2')])
        self.assertEqual(out['maximum'],'3/2')
        self.assertEqual(out['check']['sum'],'3/2')
        self.assertTrue(out['check']['valid'])
        for c,dimension in [(-1,1),(-2,0)]:
            s = weigh.solve(dict(n=1,terms=[t[0],[c,[0],[0]]]))
            self.assertEqual(s['dimension'],dimension)
            self.assertIn('pin',s['blocked'][0]['reason'])
        s = weigh.solve(dict(n=2,terms=[[1,[],[0]],[1,[0,1],[0]],[1,[],[1]]]))
        self.assertEqual(s['dimension'],0)
        self.assertIn('conflict',s['blocked'][0]['reason'])
        s = weigh.solve(dict(n=2,terms=[[1,[0,0],[0]],[-1,[0],[0]]],weights='0*'),True)
        self.assertEqual(s['dimension'],4)
        self.assertEqual(s['product'],[])

    def test_margins_exhaustive(self):
        # Every table with each size 0,1,2. Minimize over all assignments.
        for m in product(range(3),repeat=4):
            minima = {}
            for a,b,c,d in product(*(range(-i,i+1) for i in m)):
                key = (a+b,c+d,a+c,b+d)
                loss = sum(max(-x,0) for x in (a,b,c,d))
                minima[key] = min(minima.get(key,99),loss)
            for key,need in minima.items():
                r,c = list(key[:2]),list(key[2:])
                s = weigh.margins(dict(m=[list(m[:2]),list(m[2:])],row=r,col=c))
                table = s['table']
                self.assertEqual(list(map(sum,table)),r)
                self.assertEqual(list(map(sum,zip(*table))),c)
                self.assertTrue(all(abs(x)<=cap for x,cap in zip(sum(table,[]),m)))
                self.assertEqual(s['pairs'],need)
                self.assertEqual(s['separate'],min(key)>=0)
                if need and s['separate']:
                    self.assertEqual(s['cut']['excess'],need)

    def test_errors_and_cli(self):
        for d in [{},dict(n=0,terms=[]),dict(n=1,terms=[[1,[1],[]]]),
                  dict(n=1,terms=[['1/0',[],[]]]),dict(n=1,terms=[],weights='11'),
                  dict(n=1,terms=[],weights={'0':2}),dict(n=1,terms=[],allow=[False])]:
            with self.assertRaises(ValueError):
                weigh.solve(d)
        with self.assertRaises(ValueError):
            weigh.margins(dict(m=[[0,0],[0,0]],row=[1,1],col=[0,2]))
        path = str(Path(__file__).resolve().parent)
        s = subprocess.check_output([sys.executable,'-B',path,'weigh','-','--expand'],
                                    input=b'{"n":1,"terms":[[1,[],[0]]],"weights":"1"}')
        self.assertEqual(json.loads(s)['check']['collisions'],[0])


if __name__=='__main__':
    unittest.main()
