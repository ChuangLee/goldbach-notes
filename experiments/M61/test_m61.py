"""Cross-check computed support, disjoint packing, and all stored arithmetic witnesses."""
from itertools import product, combinations
from math import isqrt
import json
import unittest
import numpy as np
from chain import HERE, POINT, construct, feasible, lags
from quadratic import scores
from trial import pack, FIRST


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def word(n,xs):
    return tuple(int(not prime(t))+2*int(not prime(n-t)) for t in xs)


def dets(w):
    return tuple(sum(((w[i]&1)*(w[j]>>1)-(w[j]&1)*(w[i]>>1))**2 for i,j in t)%4
                 for t in FIRST['trees'])


class Test(unittest.TestCase):
    def test_trees_and_scalar_mimics(self):
        for name,tab in read('trees')['tables'].items():
            f = dets if name=='tree' else lambda w:tuple(a%4 for a in lags(w,2))
            p = tuple(tab['target'])
            hits = [''.join(map(str,w)) for w in product(range(4),repeat=5) if f(w)==p]
            self.assertEqual(hits,tab['preimage'])
            if name=='tree':
                self.assertEqual(len(hits),18)
                self.assertTrue(all(w.count('0')==1 and w.index('0') in (0,3) for w in hits))
            else:
                self.assertEqual(hits,['10302','10303','30302','30303'])
            self.assertEqual(len(tab['mimics']),16)
            for uv,s in tab['mimics'].items():
                self.assertNotIn('0',s)
                self.assertEqual(sum(int(c)*(a-b) for c,a,b in zip(uv,p,f(tuple(map(int,s)))))%4,0)

    def test_two_counts(self):
        for n in range(1,9):
            actual = {}
            for w in product(range(4),repeat=n):
                p = lags(w,2)
                actual[p] = min(w.count(0),actual.get(p,n))
            predicted = {p:construct(n,*p).count(0)
                         for p in product(range(n),repeat=2) if feasible(n,*p)}
            self.assertEqual(actual,predicted)

    def test_midpoint(self):
        tab = read('chain')['four']
        for k,(_,p,s) in enumerate(tab['omit']):
            self.assertNotIn('0',s)
            self.assertEqual(lags(tuple(map(int,s.rjust(10,'2'))),4),tuple(p))
            self.assertEqual([i for i in range(4) if p[i]!=POINT[i]],[k])
        for mult,s in [(0,'2'*10),(1,tab['first_real']),(2,tab['twice_unpaired'])]:
            self.assertEqual(lags(tuple(map(int,s.rjust(10,'2'))),4),tuple(mult*x for x in POINT))
            self.assertEqual('0' in s,mult==1)
        # Full words, not DP suffixes. Check the first length admitting the double.
        for n in (9,10):
            no = {lags(w,4) for w in product((1,2,3),repeat=n)}
            self.assertNotIn(POINT,no)
            self.assertEqual(tuple(2*v for v in POINT) in no,n==10)

    def test_quadratics(self):
        # Exhaust all 4^10 letters in small batches. Shorter words embed by padding.
        best = [0,0]
        for j in range(0,4**10,16384):
            z = (np.arange(j,j+16384)[:,None]>>np.arange(0,20,2))&3
            x,y = z%2,z//2
            lag,raw,red = scores(x.T,y.T)
            a,b,c,d = lag
            g = (z==0).sum(axis=1)
            e = ((z[:,2:-2]==0)*x[:,:-4]*y[:,4:]).sum(axis=1)
            self.assertTrue(np.all(red-raw==8*e))
            self.assertTrue(np.all(raw<=4*e+2*g))
            self.assertTrue(np.all(d<=2*b+e))
            self.assertTrue(np.all((d-e!=2)|(b!=1)|(a+c+2*g>=4)))
            for k,q in enumerate([raw,red]):
                best[k] = int(q[g==1].max(initial=best[k]))
        self.assertEqual(best,[6,14])
        w = tuple(map(int,'1110222'))
        self.assertEqual(scores([x&1 for x in w],[x>>1 for x in w])[1:],(6,14))

    def test_packing(self):
        start = np.array([3,5,7,9,11,13,15,23,25,29])
        for h in (2,4,6):
            xs = [set(range(i,i+4*h,h)) for i in start]
            for w in (np.ones(len(start),int),start%5+1):
                best = max(sum(w[i] for i in group)
                           for size in range(len(xs)+1) for group in combinations(range(len(xs)),size)
                           if all(not xs[i]&xs[j] for i,j in combinations(group,2)))
                self.assertEqual(best,sum(v for i,v in pack(start,w,h,4)))

    def test_arithmetic(self):
        def verify(n,h,k,example):
            xs = range(example['x'],example['x']+h*k,h)
            w = word(n,xs)
            self.assertEqual(example['word'],''.join(map(str,w)))
            self.assertEqual(example['pairs'],[[i,n-i] for i,t in zip(xs,w) if not t])
            return w
        r = read('trial')
        self.assertEqual(len(r['first']),32)
        self.assertEqual(len(r['four']),16)
        for t in r['first']:
            n = t['N']
            self.assertEqual(dets(word(n,t['trees']['example'][0])),(1,3))
            for typ in ('odd','rough'):
                v = t[typ]
                a,b = lags(verify(n,210,5,v['example']),2)
                self.assertGreater(b,2*a)
                if v['example02']:
                    self.assertEqual(lags(verify(n,210,5,v['example02']),2),(0,2))
        for t in r['four']:
            for z in t['rows']:
                self.assertEqual(lags(verify(t['N'],z['h'],z['n'],z['point']['example']),4),POINT)
                a,b,c,d = lags(verify(t['N'],z['h'],z['n'],z['wide']['example']),4)
                self.assertEqual((b,d),(1,2))
                self.assertLess(a+c,4)
        for t in read('quadratic')['rows']:
            w = verify(t['N'],30030,10,t['example'])
            _,raw,red = scores([x&1 for x in w],[x>>1 for x in w])
            self.assertTrue(raw<=0<red)

    def test_one_common_imitation(self):
        z = read('cube')
        self.assertEqual(len(z['data']),16)
        for sample in z['data']:
            seen = set()
            sides = [[],[]]
            for row,(bits,p,s) in zip(sample['rows'],z['words']):
                self.assertEqual(bits,row['bits'])
                self.assertEqual(lags(tuple(map(int,s)),4),tuple(p))
                lo = row['take']['x']
                N,h = sample['N'],z['h']
                sites = range(lo,lo+7*h,h)
                self.assertTrue(N//4<=lo and sites[-1]<N//4+N//32 and lo%2==1)
                self.assertTrue(seen.isdisjoint(sites))
                seen.update(sites)
                w = word(N,sites)
                self.assertEqual(row['take']['word'],''.join(map(str,w)))
                self.assertEqual(row['take']['pairs'],[[i,N-i] for i,t in zip(sites,w) if t==0])
                self.assertEqual(w.count(0),int(tuple(p)==POINT))
                self.assertEqual(lags(w,4),tuple(p))
                sides[bits.count('1')%2].append(p)
            self.assertEqual(len(seen),112)
            self.assertEqual([len(s) for s in sides],[8,8])
            self.assertEqual(len({tuple(p) for side in sides for p in side}),16)
            for i in range(4):
                a,b = [sorted(p[:i]+p[i+1:] for p in side) for side in sides]
                self.assertEqual(a,b)
            self.assertEqual([sum((3-a)*(2-b)*(2-c)*(d-1) for a,b,c,d in s)
                              for s in sides],[1,0])


if __name__=='__main__':
    unittest.main()
