from fractions import Fraction
from itertools import product
from random import Random
import unittest

import blind
import bounded


class TestBounded(unittest.TestCase):
    def test_exhaust(self):
        rng=Random(15151)
        for _ in range(160):
            n,m=rng.randint(1,6),rng.randint(0,4)
            scalar=lambda:rng.choice([0,-1,1,2,'2/3','-7/4'])
            names=[str(i) for i in range(n)]
            cols=[str(i) for i in range(m)]
            rows={i:{j:scalar() for j in cols} for i in names}
            caps={i:rng.randint(0,3) for i in names}
            goal={i:scalar() for i in names}
            job=dict(rows=rows,caps=caps)
            ans=blind.run(dict(op='bounded',args=[job,goal]))
            def row(v):
                return tuple(sum(w*Fraction(rows[i][j]) for i,w in v.items()) for j in cols)
            def objective(v):
                return sum(w*Fraction(goal[i]) for i,w in v.items())
            groups={}
            for w in product(*(range(1+caps[i]) for i in names)):
                v=dict(zip(names,w))
                groups.setdefault(row(v),[]).append(objective(v))
            d=max(max(t)-min(t) for t in groups.values())
            a,b=ans['worlds']
            self.assertEqual(d,Fraction(ans['diameter']))
            self.assertEqual(row(a),row(b))
            self.assertEqual(objective(a)-objective(b),d)
            self.assertFalse(a.keys()&b.keys())
            self.assertTrue(all(0<=v<=caps[i] for i,v in {**a,**b}.items()))

    def test_strict(self):
        d=dict(rows={'a':{'x':1},'b':{'x':2}},caps={'a':1,'b':1})
        g={'a':1,'b':0}
        self.assertEqual(bounded.solve(d,g)['diameter'],'0')
        d['caps']['a']=2
        self.assertEqual(bounded.solve(d,g)['diameter'],'2')
        for bad in (dict(d,caps={}),dict(d,rows=None),dict(d,caps={'a':True,'b':0}),
                    dict(d,caps={'a':1,'b':-1}),dict(d,order=0)):
            with self.assertRaises(ValueError):
                bounded.solve(bad,g)


if __name__=='__main__':
    unittest.main()
