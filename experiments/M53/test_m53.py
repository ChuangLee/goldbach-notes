import unittest
from math import gcd,prod,isqrt,log
from collections import Counter
from trade import N,S,Q,verify
from repair import Replay,integrate,M3,M4,a,b,L1,L2,rate
from escape import partial,direct,certificate,exposure
from enclose import table,S as SCALE,B


class Trade(unittest.TestCase):
    def test_divisors_and_join(self):
        rows=verify(N,S,Q)['rows']
        self.assertEqual(sum(len(r['factors'])==1 for r in rows),12)
        # Independent enumeration, using every integer d instead of factor subsets.
        c=[Counter(),Counter()]
        p=[Counter(),Counter()]
        q=[Counter(),Counter()]
        joint=[Counter(),Counter()]
        for row in rows:
            n,core,j=row['n'],row['q'],row['color']
            self.assertEqual(prod(row['factors']),N-n)
            self.assertEqual(gcd(n,N),1)
            for d in range(1,isqrt(N)+1):
                if n%d==0:
                    v=n//d
                    c[j][d,next(t for t in range(2,v+1) if v%t==0)]+=1
            d1,d2=prod(core[:2]),core[2]
            self.assertLessEqual(max(d1,d2),isqrt(N))
            self.assertGreater(d1*d2,isqrt(N))
            p[j][d1]+=1
            q[j][d2]+=1
            joint[j][d1,d2]+=1
        self.assertEqual(c[0],c[1])
        self.assertEqual(len(c[0]),259)
        self.assertEqual(p[0],p[1])
        self.assertEqual(q[0],q[1])
        self.assertFalse(set(joint[0]) & set(joint[1]))


class Shape(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.q=Replay()

    def test_bounds(self):
        lo,hi=table()
        for k in range(1,12):
            for v in range(k,14):
                x=self.q.ref(k,v)
                self.assertLessEqual(lo[k][B*v]/SCALE,x+1e-12)
                self.assertGreaterEqual(hi[k][B*v]/SCALE,x-1e-12)
        self.assertAlmostEqual(self.q.shift(1,18),.189422,5)
        self.assertAlmostEqual(self.q.shift(2,12),-.06888326,6)

    def test_density(self):
        q=self.q
        for y in (.03,.04,.055,.065,.09,.11,.124,.14,.16):
            for t in (.18,.21,.249):
                for row in [[y,t,1-y-t],[y,.165,t,1-y-.165-t],
                            [y,t,.259,1-y-t-.259],[y,t,.223,1-y-t-.223],
                            [y,.26,1-y-.26],[y,.165,.26,1-y-.165-.26]]:
                    self.assertTrue(0<=q.density(row)<=4,row)
        self.assertEqual(q.density([1]),0)
        self.assertAlmostEqual(q.density([.09,.2,.21,.22,.28]),1+rate(5))

    def test_balance_given_min(self):
        q=self.q
        for y in (.04,.1,.14):
            D=1-y
            # Independently integrate the increments seen by a tagged t, using
            # the actual pointwise densities, including the two-tag correction.
            def area(t):
                c3=(q.density([y,t,D-t])-M3)*D/(D-t)
                def f(r):
                    return (q.density([y,t,r,D-t-r])-M4)*D/(r*(D-t-r))
                cap=(D-t)/2
                q4=integrate(f,y,a,12)+integrate(f,b,cap,12)
                q4+=.5*integrate(f,a,b,64)
                return c3/t,q4/t
            mass=[integrate(lambda t:area(t)[i],a,b,48) for i in (0,1)]
            c3=q.pay(3,y)*log((D-b)/b)
            c4=q.pay(4,y)*integrate(lambda r:log((D-r-b)/b)*D/(r*(D-r)),y,a)
            self.assertLess(abs(c3+mass[0]),.0003)
            self.assertLess(abs(c4+mass[1]),.0003)

    def test_quotient(self):
        q=self.q
        for t in (.174,.201,.246):
            w=q.crossing(t)
            self.assertAlmostEqual(q.R(t,w),q.H(t,w),6)
            for v in (5,7,9,11,14,18,22):
                # Reconstruct the one-mark excess by integrating the law of y.
                d=1-t
                def diff(u):
                    y=d/u
                    q4=-M4*(L1(t,y)+L2(t,y)) if q.drop4(y,t) else 0.
                    return (q.change3(y,t)+q4+q.pair_to_single(y,t))/(u-1)
                split=sorted({6*d,v,*[z for z in (8*d,w) if 6*d<z<v]})
                result=q.H(t,v)+sum(integrate(diff,l,h,16) for l,h in zip(split,split[1:]))
                self.assertAlmostEqual(result,q.single(t,v),5)
        for v in (14,16,21):
            t,r=.20,.22
            def diff(w):return q.pair_change((1-t-r)/w,t,r)/(w-1)
            adjusted=q.shift(2,v)+integrate(diff,12,min(v,16))+integrate(diff,16,v)
            self.assertAlmostEqual(q.pair(v),adjusted,6)

    def test_dual(self):
        r=self.q.information()
        self.assertAlmostEqual(r['loss'],.6218494,5)
        self.assertAlmostEqual(r['JS_floor_nats'],.01117260,6)

    def test_mixture(self):
        from fractions import Fraction as Q
        from escape import weights,response,mixed
        for K in (3,4,7,15,29):
            for c in (Q(11,10),Q(3,2),Q(2)):
                w=weights(K,c)
                self.assertEqual(sum(w),1)
                self.assertEqual(response(0,w),1)
                for j in range(1,60):
                    self.assertLessEqual(abs(response(j,w)),c**(j+2-K)/(c-1))
            self.assertLess(Q(certificate(K,24*K)['max_error']),1/(32*K))
        self.assertEqual(mixed([Q(1,32),Q(1,10),Q(139,160)],4,Q(2)),Q(1,16))

    def test_signs(self):
        for k in range(3,15):
            self.assertTrue(certificate(k)['gap_approx']>0)
            for count in range(16):
                self.assertEqual(partial(count,k-2),direct(count,k-2))
        self.assertGreater(certificate(4,50)['gap_approx'],.012)
        self.assertEqual(exposure([.025,.035,.10,.84],4,50),0)
        self.assertEqual(exposure([.02,.03,.04,.10,.81],4,50),1)


if __name__=='__main__':
    unittest.main()
