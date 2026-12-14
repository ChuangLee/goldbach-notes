from fractions import Fraction
from math import gcd
import unittest
from power import scan, sieve, primes
from windows import first
from tiles import margin, pattern, local_price
from verify import read, trial
from couple import read as coupled


class TestM51(unittest.TestCase):
    def test_nearest_window(self):
        for p in [23,47,59,83]:
            for m in [4,8,16]:
                n = m*p
                splits = [x for x in range(2,n-1) if trial(x) and trial(n-x)]
                for V in [1,2,3,5]:
                    want = min(min(x*v%p, -x*v%p) for x in splits for v in range(1,V+1))
                    r,v,a,x = first(p,m,V,bound=p)
                    self.assertIn(x,splits)
                    self.assertEqual((r,v*x-a*p),(want,want))

    def test_order(self):
        for k in range(12,20):
            n = 2**k
            for h in range(1,5):
                s = [x for x in range(3,n,2) if pow(x,2**h,n)==1 and pow(x,2**(h-1),n)!=1]
                g = [1+(a<<(k-h)) for a in range(1,2**h,2)]
                self.assertEqual(sorted(g+[n-x for x in g]),sorted(s if h>1 else [x for x in s if x!=n-1]))
                mask = sieve(k-h,2**h,[3,5,7])
                self.assertEqual(list(mask),[int(gcd(x*(n-x),105)==1) for x in g])
        for k in range(15,21):
            n = 2**k
            h = next((h for h in range(1,6) if any(
                trial(z) and trial(n-z) for z in range(1+2**(k-h),n,2**(k-h+1)))),None)
            self.assertEqual(scan(k,5,[3,5,7])[1],h)

    def test_moments(self):
        for b in range(2,10):
            for k in range(1,2*b+1):
                for p in primes(53):
                    if p>2*b+1:
                        self.assertEqual(local_price(b,k,p),Fraction((k-1)**2,(p-1)*(p+1-k)**2))

    def test_tensor_and_same_N(self):
        for qs in [[2,3],[3,5,7],[2,3,5,7,11]]:
            l,r = pattern(qs)
            self.assertFalse(any(a*b for a,b in zip(l,r)))
            self.assertGreater(sum(l),0)
        rows = read('library')['x_by_little_endian_mask']
        self.assertEqual((rows[801],rows[2145]),(5683,3919))
        a,b = [1,0,0,0,0,1],[0,0,1,1,0,0]
        self.assertTrue(all(margin(a,d)==margin(b,d) for d in (1,2,3)))
        self.assertNotEqual(margin(a,6),margin(b,6))

    def test_one_step(self):
        for b,w in [(2,120),(3,90),(4,120),(6,180)]:
            data = coupled(b,w)
            empty = 0
            for x in range(1,w//2):
                if x*x>b*w and gcd(w,x)==1:
                    empty += not any(trial(x+a*w) and trial((b-a)*w-x) for a in range(b))
            self.assertEqual(empty,data['real_empty'])
        self.assertEqual(coupled(2,120,True)['steps'][-1][1:],[94,0,False])

    def test_join(self):
        f = read('windows')['farey']
        n = int(f['N'])
        u,v = 1+n//3,1+19*(n//37)
        self.assertEqual((u*v)%n,int(f['escape']['pair'][0]))


if __name__ == '__main__':
    unittest.main()
