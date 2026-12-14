"""Cross-check the compressed observations against direct computations."""
from itertools import product, permutations, combinations
import json
from math import prod,isqrt
from pathlib import Path
import unittest

import numpy as np
import cube
import ghost
import panel
import sweep
import walk
import window


def lists(stem):
    return json.loads(Path(__file__).with_name(stem+'.json').read_text())


def det(A):
    return sum((-1)**sum(order[j]<order[i] for j in range(len(A)) for i in range(j))
               *prod(row[j] for row,j in zip(A,order))
               for order in permutations(range(len(A))))


class Check(unittest.TestCase):
    def test_pivots(self):
        for diag in product((-1,0,1),repeat=3):
            for up in product((-1,0,1),repeat=3):
                M = np.diag(diag)
                for (i,j),v in zip(combinations(range(3),2),up):
                    M[i,j] = M[j,i] = v
                p,q,z,d = ghost.inertia(M)
                s = np.linalg.eigvalsh(M)
                self.assertEqual((p,q,z,d),(sum(s>1e-8),sum(s<-1e-8),sum(abs(s)<=1e-8),det(M)))

    def test_sweep(self):
        n = 65536
        p,_ = ghost.sieve(n)
        l = sum(1<<j for j in range(3,n,2) if p[j])
        r = sum(1<<j for j in range(3,n,2) if p[n-j])
        for w in (4,26,210,5460):
            C = sweep.cells(n,w,l,r)
            for i,j in product(range(6),repeat=2):
                self.assertEqual(C[i][j],sum(p[x+i*w]*p[n-x-j*w] for x in range(3,w,2)))
            if w==5460:
                self.assertEqual(sum(map(sum,C)),2636)
                self.assertEqual(sum(c*c for row in C for c in row),196516)

    def test_far_rows(self):
        n,w = 65542,[2420,2506]
        U,V,B,F = ghost.table(n,w)
        prime = lambda j: j>1 and all(j%d for d in range(2,isqrt(j)+1))
        self.assertEqual(V,[x for x in U if not prime(x)])
        self.assertEqual(B,[x for x in U if prime(n-x)])
        for x in U:
            for j,h in enumerate(w):
                samples = [x+(a-b)*h for a,b in permutations(range(6),2)]
                self.assertTrue(all(1<y<n//2 and not n//4<=y<n//4+n//32 for y in samples))
                self.assertEqual(sum(map(prime,samples)),F[x][j])
        self.assertEqual(ghost.sharp()['integer_min'],4)

    def test_budget(self):
        # Exhaustive tiny instances check both sides of the reduced-cost recursion.
        U = list(range(9))
        f = {i:divmod(i,3) for i in U}
        V = {0,2,3,6,7,8}
        need = ghost.hist([0,5,7],f)
        lam = 4
        low,r = ghost.dual(U,V,f,need,dict(cost=lam,u=[2,2,1],v=[-1,0,2]))
        actual = set()
        for S in combinations(U,3):
            if ghost.hist(S,f)==need:
                g = len(set(S)-V)
                actual.add((ghost.mixed(S,f)+lam*g-low,g))
        for cost,g in product(range(24),range(4)):
            self.assertEqual(bool(ghost.reachable(U,V,f,need,r,cost,g)),(cost,g) in actual)

    def test_triangle(self):
        x,v,b,A = panel.array(65536,8)
        H = 1-2*(A%2)
        M = panel.covariance(H,v,b)
        z = panel.moments(M)
        self.assertEqual(z['S'],sum(int(M[i,j])**2 for i,j in permutations(range(8),2)))
        self.assertEqual(z['R'],sum(int(M[i,j]*M[j,l]*M[l,i]) for i,j,l in permutations(range(8),3)))
        self.assertEqual(z['gap'],int(np.trace(M@M))**2-int(np.trace(M))*int(np.trace(M@M@M)))
        self.assertLessEqual(panel.moments(panel.covariance(H,v,v[:30]))['gap'],0)

    def test_distinct(self):
        n = 65536
        U,V,B,p = ghost.sets(n)
        L = n//32
        a,b = [walk.pack(t,L,n//4) for t in (V,B)]
        V,B = set(V),set(B)
        for k in (2,3,4):
            h = 210
            for r in range(k):
                rows = [tuple(x+j*h for j in range(k)) for x in range(n//4,n//4+L-(k-1)*h)
                        if ((x-n//4)//h)%k==r]
                self.assertEqual(len({x for row in rows for x in row}),k*len(rows))
                val = sum(prod(int(x in V)-int(x in B) for x in row) for row in rows)
                self.assertEqual(val,walk.signed(walk.words(a,b,L,h,k,r)))

    def test_tensor(self):
        for labels in product('LRDP',repeat=3):
            rows = [(0,1,2)]
            V = {j for j,x in enumerate(labels) if x in 'RD'}
            B = {j for j,x in enumerate(labels) if x in 'RP'}
            raw = cube.observations(rows,V,B)
            z = cube.transform(raw,cube.TO_CELLS)
            self.assertEqual(cube.transform(z,cube.TO_READS),raw)
            self.assertEqual(z[-1],prod({'D':1,'L':0,'R':0,'P':-1}[x] for x in labels))
            self.assertLessEqual(-z[-1],labels.count('P'))

    def test_physical(self):
        n = 65542
        U,V,B = cube.base_sets(n)
        u,v,b = [np.isin(np.arange(n//4,n//4+n//32),list(s)) for s in (U,V,B)]
        for k in (2,3,4):
            rows = list(cube.tuples(U,k,210))
            j = window.choose(np.flatnonzero(u),u,k,210)
            self.assertEqual([tuple(r) for r in j+n//4],rows)
            self.assertEqual(window.patterns(j,v,b,True),cube.observations(rows,V,B))

    def test_fixed_window(self):
        data = lists('window')
        hit = lambda r,i: r['results'][i]['min']<0
        self.assertEqual([sum(hit(r,i) for r in data[1:]) for i in (0,1)],[0,16])
        self.assertEqual(sum(r['results'][1]['at_5040']<0 for r in data[1:]),7)
        self.assertEqual(sum(any(x[2]==16 for x in r['results'][1]['controls']) for r in data[1:]),15)
        anchor = lists('cube')[-1]
        self.assertEqual(-anchor['added_P'],data[0]['results'][1]['at_5040'])
        self.assertEqual(anchor['full_word_sum'],[1833,1842])
        self.assertEqual(len(anchor['omissions']),16)

    def test_information_cost(self):
        for sample in lists('cuts'):
            k = len(sample['box'])
            labels = list(product('UVB', repeat=k))
            c = {'L':(1,-1,0),'R':(0,0,1),'D':(0,1,-1),'LD':(1,0,-1)}
            coeff = [prod(c[g]['UVB'.index(a)] for g,a in zip(sample['box'],word))
                     for word in labels]
            self.assertEqual(sum(v*w for v,w in zip(coeff,sample['raw'])),sample['score'])
            hits = {''.join(name) for name,v in zip(labels,coeff) if v and 'U' not in name}
            support = [frozenset(r) for r in sample['repairs']]
            self.assertTrue(all(not (a & b) for a,b in combinations(support,2)))
            self.assertEqual(len(hits),len(support))
            self.assertTrue(all(hits & s for s in support))
            for repair in sample['repairs']:
                raw = sample['raw'].copy()
                for w,delta in repair.items():
                    raw[labels.index(tuple(w))] += delta
                self.assertGreaterEqual(min(cube.transform(raw,cube.TO_CELLS)),0)


if __name__ == '__main__':
    unittest.main()
