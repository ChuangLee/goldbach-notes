import cmath
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import combinations
import math
from pathlib import Path
import json
import unittest

from rank import coefficients, direct, experiment, finite, histogram, rate, report
from probe import Probe, parameters, exceeds, report as probe_report


def phase(w, a, R):
    d = math.sqrt(R*R-a*a)
    return cmath.atan((w-a)/d)


class TestTransform(unittest.TestCase):
    def test_direct_and_inverse(self):
        for X, s in ((1,Q(1,4)),(7,Q(1,16)),(13,Q(1,32)),(28,Q(1,512))):
            a = list(coefficients(X,s,64))
            w = [t[0] for t in a]
            q = [sum(w)] + [t[1] for t in a]
            for j in range(1,len(q)):
                self.assertEqual(direct(w,j),q[j])
                self.assertEqual(sum((-1)**i*math.comb(j,i)*q[i] for i in range(j+1)),
                                 sum(w[j:]))
            self.assertTrue(any(x<0 for x in w))

    def test_row_ranks_from_all_subsets(self):
        M = 9
        U = 512
        h = 2*(M+2)
        small = [Q(1,2*h),Q(1,39),Q(1,38),Q(1,h),Q(1,17),Q(1,13)]
        rows = [(Q(2,7),small+[1-sum(small)]),
                (-1,[Q(1,31),Q(30,31)]),
                (-2,[Q(1,U),Q(1,32),1-Q(1,U)-Q(1,32)])]
        v = histogram(rows,U,M)
        self.assertEqual(v[:5],[-1,Q(2,7),Q(2,7),Q(2,7),0])
        weights = [x for x,y in coefficients(6,Q(1,32),M)]
        expected = 0
        for sign,t in rows:
            if min(t)*U <= 1:
                continue
            for x in t:
                if not 1 < 2*h*x <= 2:
                    continue
                smaller = [y for y in t if y<x]
                for r in range(M+1):
                    for selected in combinations(smaller,r):
                        self.assertLess(x+sum(selected),Q(1,2))
                        expected += sign*(-1)**r*sum(weights[r:])
        self.assertEqual(expected,sum(t*direct(weights,j) for j,t in enumerate(v)))
        self.assertEqual(histogram([(m,t[::-1]) for m,t in rows],U,M),v)
        with self.assertRaises(ValueError):
            histogram([(1,[Q(1,2),Q(1,2)])],U,M)

    def test_cost_order_and_depth(self):
        for X in (4,20,40):
            for inv in (8,32,128):
                z = experiment(X,inv,save=True)
                w = list(map(D,z['depth']))
                p = [D(-X).exp()*X**r/math.factorial(r) for r in range(len(w))]
                # Sum depth before order, separately from rank.py.
                price = sum(p[r]*sum(map(abs,w[r:])) for r in range(len(w)))
                net = sum(p[r]*abs(sum(w[r:])) for r in range(len(w)))
                self.assertLessEqual(net,price)
                self.assertAlmostEqual(float(z['cost_by_depth']),float(price),places=12)
                self.assertAlmostEqual(float(z['cost_by_order']),float(net),places=12)

    def test_involutive_endpoint(self):
        rows = list(coefficients(9,Q(0),40))
        w,q = zip(*rows)
        a = [2*x - (w[i-1] if i else 0) for i,x in enumerate(w)]
        d = [2*x - (q[i-1] if i else 0) for i,x in enumerate(q)]
        self.assertEqual([sum(a[j]*d[n-j] for j in range(n+1)) for n in range(41)],
                         [1]+40*[0])

    def test_arc_and_chord(self):
        for a,R in ((.5,1.125),(.41,.89),(.5,1.0)):
            A = phase(R,a,R).real
            d = math.sqrt(R*R-a*a)
            for i in range(-19,20):
                z = R*cmath.exp(1j*math.acos(a/R)*i/20)
                self.assertAlmostEqual(phase(z,a,R).real,A,places=12)
                self.assertAlmostEqual(phase(a+1j*d*i/20,a,R).real,0)
                for r in (.3,.6,.85):
                    self.assertLessEqual(phase(r*z,a,R).real,phase(r*R,a,R).real+1.e-14)
                    w = -r*z/R/(1-r*z/R)
                    self.assertLessEqual(phase(w,.5,R).real,1.e-14)
        # Numerical normal derivative of harmonic measure at the limiting cap.
        step = 1.e-6
        h = 1-phase(1-step,.5,1).real/phase(1,.5,1).real
        self.assertAlmostEqual(step/h,math.pi/(3*math.sqrt(3)),places=5)

    def test_finite_constants_and_rates(self):
        self.assertTrue(all(Q(v)>0 for v in finite()['margins'].values()))
        self.assertEqual(finite()['xi'],'1/1048576')
        for s in (Q(0),Q(1,512),Q(1,16),Q(1,4)):
            lo,hi = rate(s,10)
            P = (1+2*float(s))**2
            d = math.sqrt(P-.25)
            beta = (1-2*float(s))*P*math.atan(.5/d)/d
            self.assertLess(float(lo),beta)
            self.assertGreater(float(hi),beta)
            self.assertGreater(lo, Q(3,5) if s<=Q(1,512) else 0)
        self.assertLess(max(y*(1-math.log(y)) for y in (.25,2.02)),.6)

    def test_precision_and_replay(self):
        for inv in (16,64,512):
            self.assertEqual(experiment(1024,inv,75),experiment(1024,inv,110))
        self.assertEqual(json.loads(Path(__file__).with_name('rank.json').read_text()),report())


class TestTransfer(unittest.TestCase):
    def test_integer_and_rational_cutoffs(self):
        h = 32768
        p = Probe(h)
        # Exact endpoints with q^b=N, and the same columns by ratio to log N.
        for b in (h,2*h,3*h,4*h):
            N = 1 << b
            factors = [2,3,7,23]
            self.assertFalse(exceeds(2,b,N))
            self.assertTrue(exceeds(2,b+1,N))
            self.assertEqual(p.integral_row(N,factors),p.row([math.log2(q)/b for q in factors]))
        self.assertEqual(p.integral_row(N,[2,3,3,5]),0)
        self.assertEqual(p.row([Q(1,p.U),Q(1,2*h),Q(1,h),Q(2,3)]),0)
        self.assertEqual(p.row([Q(1,2*h),Q(1,h),1-Q(3,2*h)]),p.prefix[1])
        self.assertEqual(p.row([Q(1,h),Q(2,h),1-Q(3,h)]),0)

    def test_phase_and_prices(self):
        self.assertEqual(len(parameters()),3)
        for inv in (4,16,512):
            z = Probe(16384,inv)
            self.assertLess(float(z.l1),1)
            lo,hi = rate(Q(1,inv),20)
            weights = [w for w,q in coefficients(z.X,D(1)/inv,18,D(1))]
            scale = (-z.X*D(str(float(lo)))).exp()/D(z.M).sqrt()
            for j in range(1,18):
                a = sum((-1)**i*math.comb(j-1,i)*weights[i] for i in range(j))
                self.assertAlmostEqual(float(z.prefix[j]-z.prefix[j-1]),float(a*scale),places=11)
        self.assertEqual(json.loads(Path(__file__).with_name('probe.json').read_text()),probe_report())

    def test_contour_shift(self):
        # A double pole B(z)=1/(1+z)^2 produces r_n=(-1)^(n-1)*n.
        # Check (9) numerically on a separate finite law for K.
        K = [0,1,1,2,4,7]
        A = [sum(math.comb(k,j) for k in K)/len(K) for j in range(max(K)+1)]
        for r in range(5):
            direct_sum = sum(a*(-1)**(j+r+1)*(j+r+2) for j,a in enumerate(A))
            residue = 0j
            for i in range(128):
                z = -1+0.25*cmath.exp(2j*math.pi*i/128)
                pgf = sum((1+z)**k for k in K)/len(K)
                residue += z**(r+2)*pgf/(z+1)/128
            self.assertAlmostEqual(abs(residue-direct_sum),0,places=10)


if __name__ == '__main__':
    unittest.main()
