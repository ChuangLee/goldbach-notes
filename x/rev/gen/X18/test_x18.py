"""No prime search. Run with python3 -m unittest discover -s x/rev/gen/X18."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import unittest
import json

from area import minimum
from check import report


class X18(unittest.TestCase):
    def test_finite_identities(self):
        self.assertEqual(report(),json.loads(Path(__file__).with_name("check.json").read_text()))

    def test_affine_segments(self):
        for jumps in product((-2,0,3),repeat=4):
            rows = list(zip([0,1,1,2],jumps))
            got = minimum(reversed(rows),"1/2",3,"1/7")
            val,x = min((F(1,7)+sum(a*max(0,t-u) for u,a in rows),t)
                        for t in map(F,["1/2",1,2,3]))
            self.assertEqual((got["upper"],got["at"]),(val,x))

    def test_omitted_is_explicit(self):
        with self.assertRaises(TypeError):
            minimum([],0,3)
        with self.assertRaises(ValueError):
            minimum([[2,0.1]],1,3,0)
        with self.assertRaises(ValueError):
            minimum([],4,3,0)
        out = minimum([[0,1],[2,-4],[3,5]],2,4,1)
        self.assertEqual(out,dict(at=3,upper=0,left=-3,right=2))

    def test_only_first_row_changes(self):
        # Deleting negative prime contributions increases the jump at zero.
        base = [[0,-3],[1,2],[2,4]]
        for t in [1,2,3]:
            delta = minimum(base+[[0,2]],t,t,0)["upper"]-minimum(base,t,t,0)["upper"]
            self.assertEqual(delta,2*t)

    def test_switched_supports(self):
        # Artificial log units. In the first term b=u/d, in the second b=d/P.
        L,H = F(5000),F(4)
        for logq,ell,theta,t in product((0,H/8),(F(1,3),F(2,5)),(0,1),(H,4*H)):
            j = 16*H-1
            r,logP = L/2-j,j+theta
            logU,logu = L-logq-j,L-ell-logq-logP
            logd = L/2-t
            first,second = logu-logd,logd-logP
            self.assertEqual(first,r-logq+(logu-logU)+t)
            self.assertEqual(second,r-theta-t)
            for b in (first,second):
                self.assertLessEqual(2*b,logU-H)
                self.assertLessEqual(abs(b-r),8*H)
