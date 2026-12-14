from itertools import product
from math import gcd, isqrt
import json
import unittest
import numpy as np
from scan import H, F, Q, HERE, PLAN, RED, layout, sieve, words
from theory import score, classify, weigh
import audit
import cross
import refine


def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


class M62(unittest.TestCase):
    def test_words(self):
        for v,w in product(range(32),repeat=2):
            l,r = (list(map(int,words[t])) for t in (v,w))
            a,b,c,d = [sum(x*y for x,y in zip(l,r[j:])) for j in range(1,5)]
            f = 4*(d-b*b)-a-c
            self.assertEqual(F[v,w],f)
            self.assertEqual(Q[v,w],f+8*l[0]*(1-l[2])*(1-r[2])*r[4])
            if v|w==31:
                for m in PLAN['weights']:
                    on = all(y in (x,'*') for x,y in zip(words[v],m))
                    self.assertEqual(RED[m][v,w],on*f)
        s = json.loads((HERE/'mask.json').read_text())
        self.assertEqual(s,dict(score(5),weights='1000*'))
        self.assertEqual(weigh.solve(s)['check']['collisions'],[1,2,3])

    def test_flip_classes(self):
        for n in range(1,8):
            # Sweep one-bits to the right, checking the singleton coefficient.
            for raw in [True,False]:
                terms = score(n,raw)['terms']
                for v in product([0,1],repeat=n):
                    for i in range(n):
                        coeff = sum(a for a,l,r in terms if r==[i] and all(v[j] for j in l))
                        self.assertEqual((coeff+sum(v[i-j] for j in (1,3) if j<=i))%4,0)
        self.assertEqual(classify()[-1]['raw_zero'],1008)

    def test_signed(self):
        rows = json.loads((HERE/'scan.json').read_text())
        hist = np.array([row['hist'] for row in rows])
        z = audit.signed(hist)
        self.assertEqual(int(z.min()),87)
        # Reconstruct every full clean moment by multiplying simple one-site bases.
        phi = np.array([[1,1,1,1],[0,1,0,1],[0,0,1,1]])
        moments = np.array([[1]])
        for i in range(5):
            moments = np.kron(moments,phi)
        codes = [sum(4**i*(((a>>i)&1)+2*((b>>i)&1)) for i in range(5))
                 for a,b in product(range(32),repeat=2)]
        no = [sum(v*4**(4-j) for j,v in enumerate(w))
              for w in product((1,2,3),repeat=5)]
        np.testing.assert_array_equal(hist.reshape(-1,1024)@moments[:,codes].T,z@moments[:,no].T)

    def test_disjoint_starts_and_margins(self):
        for r in json.loads((HERE/'cross.json').read_text()):
            seen = set()
            for h in r['witnesses9']:
                s = weigh.margins(h)
                self.assertEqual(s['pairs'],h['need'])
                self.assertTrue(s['separate'])
                self.assertTrue(seen.isdisjoint(h['centers']))
                seen.update(h['centers'])
                self.assertEqual(h['truth'],sum(prime(x) and prime(r['N']-x) for x in h['centers']))
        d = json.loads((HERE/'margins.json').read_text())
        n = d['N']
        p = sieve(n)
        row = cross.trial(n,p)
        example = next(h for h in row['witnesses9'] if h['prefix']==d['prefix'])
        self.assertEqual({k:example[k] for k in d if k!='N'},{k:v for k,v in d.items() if k!='N'})
        self.assertEqual(weigh.margins(d)['pairs'],2)
        # Reconstruct the two reports one group at a time.
        x = layout(n)
        prefix = np.ones_like(x,dtype=bool)
        for i,b in enumerate(d['prefix']):
            prefix &= p[x+(40+i)*H]==int(b)
        starts = x[prefix].tolist()
        self.assertEqual(len(starts),40)
        self.assertTrue(all(gcd(t,H)==gcd(n-t,H)==1 for t in starts))
        for j,key in [(49,'row'),(50,'col')]:
            self.assertEqual([sum(1-prime(t)-prime(n-t) for t in starts if prime(t+j*H)==b)
                              for b in (0,1)],d[key])

    def test_frozen_trials(self):
        a = json.loads((HERE/'scan.json').read_text())
        b = json.loads((HERE/'refine.json').read_text())
        c = json.loads((HERE/'cross.json').read_text())
        self.assertEqual([r['N'] for r in a],[r['N'] for r in b])
        self.assertLess(a[-1]['N'],c[0]['N'])
        self.assertEqual([sum(r['frontier'][k]['maximum']>0 for r in a) for k in range(6)],
                         [0,0,10,27,30,30])
        self.assertEqual(sum(r['rows'][refine.HOLD]['test'] for r in b),-7804)
        self.assertEqual(min(r['rows'][refine.HOLD]['bound'] for r in b),91)
        self.assertEqual(sum(bool(r['witnesses9']) for r in c),30)
        self.assertEqual(sum(len(r['witnesses9']) for r in c),68)
        self.assertEqual(min(r['rows'][5]['forced'] for r in c),3)


if __name__=='__main__':
    unittest.main()
