"""Independent small regressions for the fixed-dictionary price engine."""
from pathlib import Path
import json
import unittest

from amplify import Field, eye, solve


class TestLift(unittest.TestCase):

    def test_fields(self):
        for q in (2,3,4,5,7,8,9,16,25,27):
            f=Field(q)
            for a in range(q):
                self.assertEqual(f.add(f.neg(a),a),0)
                if a:
                    self.assertEqual(f.mul(a,f.inv(a)),1)
                for b in range(q):
                    self.assertEqual(f.mul(a,f.add(a,b)),f.add(f.mul(a,a),f.mul(a,b)))
        for q in (True,0,1,6,12,15,21):
            with self.assertRaises(ValueError):
                Field(q)

    def test_invalid(self):
        d=dict(q=3,target=[1,1],columns=eye(2))
        for change in (dict(r=True),dict(r=0),dict(columns=[]),dict(columns=[[1,0]]),
                       dict(target=[0,0]),dict(target=[3,1]),dict(target=[1,1,1]),
                       dict(columns=[[True,1],[1,1]]),dict(prices=[0,0])):
            with self.assertRaises(ValueError):
                solve(dict(d,**change))
        with self.assertRaises(ValueError):
            Field(5).inverse([[1,2],[2,4]])

    def test_scalar(self):
        for d in [dict(q=5,columns=eye(3),target=[1,0,1]),
                  dict(q=5,columns=eye(3)+[[1,1,2]],target=[1]*3)]:
            a=solve(d)
            self.assertEqual((a['obstruction'],a['witness']['cost'],a['exact']),('scalar',2,4))
        for r in [1,3,5]:
            a=solve(dict(q=5,columns=eye(3)+[[1,2,3]],target=[1,2,3],r=r))
            self.assertEqual(a['exact'],r)

    def test_classification(self):
        for w,extras,ok in [(4,[[1,2,0,0],[0,0,1,3]],True),
                    (4,[[1,2,0,0],[0,3,2,0]],False),
                    (4,[[1,2,0,0],[1,2,4,0]],False),
                    (4,[[1,2,3,0],[1,3,4,0]],False),
                    (3,[[1,2,3],[2,4,6]],True)]:
            a=eye(w)+extras+[[0]*w,[1]+[0]*(w-1)]
            for cols in (a,a[::-1]):
                d=solve(dict(q=7,columns=cols,target=[1]*w,r=5))
                self.assertEqual(d['full'],ok)
                if ok:
                    self.assertEqual(d['exact'],5*w)
                else:
                    cert=d['witness']
                    self.assertLess(cert['cost'],w*cert['size'])
                    self.assertLessEqual(len(cert['terms']),w+2)
                    self.assertLess(d.get('exact',d.get('upper')),5*w)

    def test_interpolation(self):
        for j in range(2,5):
            for r in (1,2,3,5,8):
                d=solve(dict(q=7,columns=[[1,i,pow(i,j,7)] for i in range(7)],
                             target=[0,0,1],r=r))
                k=j-1
                self.assertEqual((d['order'],d['exact']),(k,2*r+(r+k-1)//k))
        # No affine chart covers these six directions over the original field.
        d=dict(q=5,columns=[[1,i,pow(i,3,5)] for i in range(5)]+[[0,1,1]],
               target=[0,0,1],r=2)
        for j in range(6):
            a=solve(dict(d,capacities=[int(i!=j) for i in range(6)]))['allocation']
            self.assertEqual(a['feasible'],j not in (2,3))
            if not a['feasible']:
                self.assertLess(a['attempts'][0]['available'],5)

    def test_payment(self):
        doc=json.loads((Path(__file__).resolve().parents[2]/'experiments/X46/example.json').read_text())
        for price,cost,count in [([9]+[1]*6,8,8),([1]*7,7,7),([0]*7,0,7)]:
            res=solve(dict(doc,prices=price))
            a=res['allocation']
            self.assertEqual((res['exact'],a['price'],a['downloads']),(7,cost,count))
            self.assertEqual(a['price'],sum(p*n for p,n in zip(price,a['loads'])))
        for kw in (dict(prices=[-1]*7),dict(prices=[0]*8),dict(capacities=[1.5]*7),
                   dict(capacities=[False]*7)):
            with self.assertRaises(ValueError):
                solve(dict(doc,**kw))

    def test_exhaust_binary_rows(self):
        # In characteristic two the all-ones target saves a column
        # precisely when a binary extra has two nonzeros or more.
        for w in range(1,6):
            for e in range(1<<w):
                c=[(e>>i)&1 for i in range(w)]
                d=solve(dict(q=2,columns=eye(w)+[c],target=[1]*w))
                self.assertEqual(d['full'],sum(c)<2)
