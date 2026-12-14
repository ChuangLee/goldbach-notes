"""Check arithmetic on original atoms before and after hiding the selectors."""
from contextlib import closing
from fractions import Fraction
from itertools import product
from math import prod
import unittest

import atlas
import schedule
import terms


A={'a':[[0,3],[2],[3,4]],'b':[[0,3,4],[1]]}
L={'a':[[1]],'b':[[1]]}
E={'join':[['a'],['b']],'meet':[['a','b']]}


class Weighted(unittest.TestCase):
    def test_exact_replay(self):
        for rates in ([[1,4,1],[2,6,3],[1,7,1],[2,3,4],[9,10,1]],[[1,2,c] for c in range(1,6)]):
            t=schedule.Jobs(A,E,rates=[[j,*v] for j,v in enumerate(rates)])
            try:
                z=t.solve(True)
                for mode,declared in z['loss'].items():
                    total=Fraction()
                    for bits in product((0,1),repeat=5):
                        p=prod(Fraction(u if b else d-u,d) for b,(u,d,c) in zip(bits,rates))
                        ones={i for i,b in enumerate(bits) if b}
                        trial=t.play(mode,ones.__contains__)
                        reads=[x[1] for x in trial['reads']]
                        self.assertEqual(len(reads),len(set(reads)))
                        self.assertEqual(trial['answers'],{k:any(set(g)<=ones for g in h) for k,h in A.items()})
                        total+=p*sum(rates[i][2] for i in reads)
                    self.assertEqual(total,Fraction(declared,z['mass']))
            finally:
                t.close()

    def test_directed_literal(self):
        p=dict(extra=E,rates=[1,2,2])
        s,t=[3,4,1],[1,4,1]
        for a,b,r,n in ((L,A,[s,t],0),(L,A,[t,s],1),(A,L,[s,t],1),(A,L,[t,s],0)):
            m=schedule.combine(schedule.profile(a,p),schedule.profile(b,p),dict(selectors=r))
            real=schedule.select(a,b,[5,6])
            rates=[[i,1,2,2] for i in range(5)]+[[i+5,*q] for i,q in enumerate(r)]
            full=schedule.profile(real,dict(extra=E,rates=rates))
            self.assertEqual(len(full['rates']),7)
            full['rates']=full['rates'][:-2]
            self.assertEqual(m,full)
            self.assertEqual(m['raw']['a'],n)
        with closing(atlas.connect()) as db:
            self.assertEqual(terms.evaluate(db,'term:borrow')['value']['raw']['a'],0)
            self.assertEqual(terms.evaluate(db,'term:reverse-price')['value']['raw']['a'],1)

    def test_sharp_failure(self):
        x=dict(q=[[0]])
        left=schedule.profile(x,dict(rates=[1,4,1]))
        both=schedule.select(x,x,[1,2])
        pair=[[1,4,1],[1,4,2]]
        direct=schedule.solve(both,dict(rates=[[0,1,4,1],[1,*pair[0]],[2,*pair[1]]]))
        self.assertEqual(Fraction(direct['loss']['free'],direct['mass']),Fraction(11,4))
        self.assertLess(Fraction(11,4),Fraction(27,8))
        with self.assertRaisesRegex(ValueError,'price bound'):
            schedule.combine(left,left,dict(selectors=pair))

    def test_invalid(self):
        for r in ([True,3,2],[0,3,1],[1,1,1],[1,2,0],[1,3,.5],[[0,1,2,1]],
                  [[1,1,2,1],[1,1,2,1]],[[1,1,2,1],['x',1,2,1]]):
            with self.assertRaises(ValueError):
                schedule.solve(L,dict(rates=r))
        x=schedule.profile(L,dict(rates=[2,4,2]))
        self.assertEqual(x['rates'],[[1,1,2,2]])
        p=dict(selectors=[[1,2,1],[1,2,1]])
        y=schedule.profile(L,dict(rates=[1,3,3]))
        with self.assertRaisesRegex(ValueError,'shared'):
            schedule.combine(x,y,p)
        for u,v,w in ((x,x,{}),(x,x,dict(p,double=1)),(x,x,dict(selectors=[])),
                      (dict(x,floor=[[1,1],[4,1]]),x,p),(x,schedule.profile(L),p)):
            with self.assertRaises(ValueError):
                schedule.combine(u,v,w)


if __name__=='__main__':
    unittest.main()
