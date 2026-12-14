"""Independent checks of the formal convolution identities and error budgets."""
from fractions import Fraction as F
import importlib.util
from itertools import permutations
import json
from pathlib import Path
import unittest

_spec = importlib.util.spec_from_file_location("x20_transfer", Path(__file__).with_name("transfer.py"))
t = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(t)
_mom = importlib.util.spec_from_file_location("x20_moments", Path(__file__).with_name("moments.py"))
m = importlib.util.module_from_spec(_mom)
_mom.loader.exec_module(m)


class AdjacentMoments(unittest.TestCase):
    def test_r19_projection_order(self):
        v = ('q','q','s')
        self.assertIsNone(m.quotient_powers(v, squarefree=True))
        self.assertEqual(m.quotient_powers(v, ['q'], True), ('q','s'))
        self.assertEqual(m.quotient_powers(v, ['q','s']),m.quotient_powers(v,['s','q']))
        self.assertIsNone(m.quotient_powers(v,['r']))
        self.assertEqual(m.quotient_powers(v,v), ())

    def test_direct_measures(self):
        # A different, independent discrete measure at every depth.
        shapes = {1:(2,4,5,8), 2:(3,4,9), 3:(3,6), 4:(2,)}
        def value(j,a):
            pts = shapes[j]
            self.assertEqual(len(a),len(pts))
            total = F(0)
            for order in permutations(pts):
                val = F(j+1,j+3)
                for x,power in zip(order,a):
                    val *= F(x, sum(pts))**power
                total += val
            return total / m.factorial(len(a)) / m.mass(a)
        for a in ((1,2,3,4), (4,2,2,3), (3,2,2,2), (2,2,2), (1,2), (5,)):
            start = 5-len(a)
            compiled = m.compile_tests(a,start)
            actual = F(0)
            for term in compiled['tests']:
                b,j = term['child'],term['depth']
                actual += term['coefficient']*(value(j,(1,)+b)-value(j+1,b))
            self.assertEqual(actual,value(start,a)-value(4,(1,)))
            self.assertEqual(compiled['omega'],5)

    def test_beta_normalization(self):
        for a in ((1,1),(1,3,2),(2,2,2),(3,1,5,2)):
            self.assertEqual(m.beta_step(a)*m.mass(a[1:]),m.mass(a))
        self.assertEqual(m.compile_tests((2,2,2))['coefficient_norm'],14)
        self.assertEqual(m.mass((1,1)),F(1,2))
        for bad in ([],[1,0],[1,True],[2,-1]):
            with self.assertRaises(ValueError):
                m.compile_tests(bad)

    def test_pair_symmetry(self):
        self.assertEqual(m.pair_basis(2), {1:1})
        self.assertEqual(m.pair_basis(4), {1:-1,3:2})
        for x in (F(1,2),F(1,3),F(1,7)):
            def scale(k):
                return F(k,2)*(x**(k-1)+(1-x)**(k-1))
            for b in (1,2,3,4,7,12):
                coeffs = m.pair_basis(b)
                self.assertTrue(all(k%2==1 for k in coeffs))
                self.assertEqual(sum(v*scale(k) for k,v in coeffs.items()),scale(b))
            self.assertEqual(scale(3)-1, (3*(1-2*x)**2-1)/4)


class Transfer(unittest.TestCase):
    def test_outward_intervals(self):
        mid, r, tail = t.kernel()
        self.assertEqual((mid[0], r[0]), (F(1, 2), 0))
        for i in range(1, 14, 2):
            a, b = t.layers.reference(i+1, 50)
            self.assertLessEqual(mid[i]-r[i], a)
            self.assertGreaterEqual(mid[i]+r[i], b)
        self.assertGreater(tail, t.layers.reference(18)[1]-t.layers.reference(16)[0])

    def test_inverse_signs_by_forward_substitution(self):
        mid, r, _ = t.kernel()
        # The first seven terms depend only on c_2,c_4,c_6. Propagate exact intervals.
        vals = [(F(2), F(2))]
        for i in range(1,7):
            low = high = F(0)
            for d in range(1,i+1):
                choices = [-2*x*y for x in (mid[d]-r[d],mid[d]+r[d]) for y in vals[i-d]]
                low += min(choices)
                high += max(choices)
            self.assertGreater(min(low*(-1)**i,high*(-1)**i), 0)
            vals.append((low,high))
        self.assertLess(sum(max(abs(a),abs(b)) for a,b in vals),
                        F(t.seven()['inverse_norm_ceiling'], t.SCALE))
        self.assertGreater(t.seven()['conditional_floor'], 15_000_000)

    def test_whole_layer_parity_and_jump(self):
        self.assertLess(t.flat()['off_constant_ceiling'], 49_111_100)
        self.assertLess(t.all_distances()['inverse_norm_ceiling'], 518_000_000)
        self.assertGreater(t.all_distances()['retained_floor'], 13_600_000)
        self.assertEqual(t.phase([1,1])['A7'], '2')
        self.assertEqual(t.phase([1,0])['k2_cost_floor'], [69_314_718])
        self.assertTrue(all(v > 9_900_000 for v in t.report()['gradual']['k2_cost_floor']))

    def test_nonconstant_sequences_and_coefficients(self):
        # A formal kernel, different from X19, with p(1)=1, p(-1)=0.
        p = (F(1,2),F(3,4),0,F(-1,4))
        a = [F(x, 5) for x in (1,8,4,2,7,9,4,5)]
        u = [F(2), F(-3), F(9,2)]
        self.assertEqual(t.convolve(u,p)[:3], [1,0,0])
        # Check transfer modulo z^3 against a direct alternating closure at depth 3.
        a[4:7] = [2-a[3],a[3],2-a[3]]
        z = [sum(p[i]*a[j+i] for i in range(4))-1 for j in range(3)]
        self.assertEqual(sum(v*w for v,w in zip(u,z)), a[0] + a[3] - 2)

    def test_cost_and_residual(self):
        self.assertLess(t.same_layer()['residual_ceiling'], 170500)
        self.assertGreater(t.same_layer()['conditional_floor'], 13000000)
        self.assertGreater(t.same_layer(1, cost='1/16')['conditional_floor'], 17000000)
        self.assertFalse(t.same_layer(7,'3/2','1/20')['positive_margin'])
        self.assertGreater(t.residual(t.Q[:-4],[1,1]), t.residual(t.Q,[1,1]))

    def test_input_bounds(self):
        for fn,args in ((t.same_layer,(0,)),(t.same_layer,(2,)),(t.same_layer,(7,0.5)),
                        (t.same_layer,(7,'1','-1')), (t.phase,([],)), (t.phase,([2],))):
            with self.assertRaises(ValueError):
                fn(*args)

    def test_replay(self):
        self.assertEqual(t.report(), json.loads(Path(__file__).with_name('check.json').read_text()))
