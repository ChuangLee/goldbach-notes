"""Price, certify and then compose actual research questions."""
from contextlib import closing
from fractions import Fraction
import json
import unittest

import atlas
import schedule
import terms


def read(name):
    return json.loads((atlas.ROOT/'experiments/X35'/(name+'.json')).read_text())


P=dict(extra={'join':[['a'],['b']],'meet':[['a','b']]})
A={'a':[[0,3],[2],[3,4]],'b':[[0,3,4],[1]]}
B=dict(a=A['b'],b=A['a'])


class Schedule(unittest.TestCase):
    def test_price(self):
        for g in ({'q':[[]],'r':[]},{'q':[[1]],'r':[[1],[2]]},A,B):
            a=schedule.Jobs(g)
            try:
                model=a.solve(True)
                for mode,cost in model['loss'].items():
                    mass=0
                    for x in range(model['mass']):
                        ones={u for i,u in enumerate(a.xs) if x>>i&1}
                        play=a.play(mode,ones.__contains__)
                        self.assertEqual(len(play['reads']),len(set(i for _,i,_ in play['reads'])))
                        self.assertEqual(play['answers'],{k:any(set(p)<=ones for p in v) for k,v in g.items()})
                        mass+=len(play['reads'])
                    self.assertEqual(mass,cost)
                self.assertEqual(model['minimum'],model['by_budget'][0])
            finally:
                a.close()

    def test_menus(self):
        g=dict(a=[['x']],b=[['x']])
        w=schedule.solve(g,dict(P,at=['x']))
        self.assertEqual(w['minimum'],[['a'],['b'],['join'],['meet']])
        self.assertEqual(w['mass'],2)
        self.assertEqual(w['at']['raw']['answers'],{'a':True,'b':True})
        self.assertEqual(w['at']['free']['reads'],[[None,'x',1]])
        self.assertEqual(schedule.solve(A,P)['loss'],dict(free=104,raw=104,expanded=104,fixed=108))
        self.assertEqual(schedule.solve(A,dict(P,order=['b','a']))['loss']['fixed'],104)

    def test_selector(self):
        g=schedule.select(A,B,[5,6])
        x,y=schedule.profile(A,P),schedule.profile(B,P)
        self.assertEqual(x['raw'],dict(a=1,b=0))
        self.assertEqual(y['raw'],dict(a=0,b=1))
        z=schedule.combine(x,y)
        self.assertEqual(z,schedule.profile(g,P))
        self.assertEqual(z['raw'],dict(a=1,b=1))
        self.assertEqual(z['expanded'],dict(a=1,b=1,meet=0,join=0))
        a=schedule.solve(g,dict(P,frontier=True))
        self.assertEqual(a['loss'],dict(free=464,raw=468,expanded=464,fixed=468))
        self.assertEqual(a['interrupt'],dict(raw=1,expanded=0))
        self.assertIn(['a','b'],a['by_budget'][1])
        t=schedule.combine(x,y,dict(double=63))
        self.assertEqual(Fraction(*t['mean']),4-Fraction(3,2**66))
        self.assertEqual(t['expanded'],z['expanded'])
        for u in (0,1):
            for v in (0,1):
                sample={5} if u else set()
                if v:
                    sample.add(6)
                for site in (1,2):
                    ones=sample|{site}
                    act=lambda g:{k:any(set(p)<=ones for p in paths) for k,paths in g.items()}
                    self.assertEqual(act(g),dict(a=bool(u),b=bool(u)) if u==v else act(A if u else B))

    def test_literal(self):
        x=schedule.profile(A,P)
        self.assertEqual(x['raw_relief'],[[1,dict(a=0)]])
        for i in (0,1,4,7):
            y={'a':[[i]],'b':[[i]]}
            p=schedule.combine(x,schedule.profile(y,P))
            self.assertEqual(p,schedule.profile(schedule.select(A,y,[5,6]),P))
            self.assertEqual(p['raw']['a'],int(i!=1))
            self.assertNotIn('raw_relief',p)

    def test_errors(self):
        for bad in (lambda:schedule.Jobs({}),lambda:schedule.Jobs(A,{'a':[[0]]}),
                    lambda:schedule.Jobs(A,{'x':[['missing']]}),
                    lambda:schedule.Jobs(A,None,['b']),lambda:schedule.Jobs({'x':[list(range(11))]}),
                    lambda:schedule.profile({'q':[[]]}),lambda:schedule.profile({'a':[[0]]},P),
                    lambda:schedule.profile(A,{'extra':{'k':[]}}),
                    lambda:schedule.select(A,B,[0,5]),lambda:schedule.select(A,B,[5,5]),
                    lambda:schedule.select(A,{},[5,6]),lambda:schedule.solve(B,{'at':[8]}),
                    lambda:schedule.solve(A,{'order':True}),lambda:schedule.solve(A,{'oops':0})):
            with self.assertRaises(ValueError):
                bad()
        x=schedule.profile(A,P)
        for y in [dict(x,mean=[0,0]),dict(x,jobs=False),dict(x,raw={'a':4,'b':2}),
                  dict(x,literal=1),dict(x,raw_relief=[[1,{'b':0}]]),schedule.profile(A)]:
            with self.assertRaises(ValueError):
                schedule.combine(x,y)

    def test_advance(self):
        layout=read('layout')
        p=layout['policy']
        for mode in schedule.MODES:
            a=schedule.follow(p,layout['sites'],mode,lambda x:x%3==0)
            paid=[]
            for _,x,v in a['reads']:
                self.assertEqual(schedule.advance(layout,dict(mode=mode,seen=paid)),dict(ask=x,paid=len(paid)))
                paid.append([x,v])
            self.assertEqual(schedule.advance(layout,dict(mode=mode,seen=paid)),dict(answers=a['answers'],paid=len(paid)))
            with self.assertRaises(ValueError):
                schedule.advance(layout,dict(mode=mode,seen=paid+paid[:1]))
        for seen in ([[0,1]],[[55817,2]],[None]):
            with self.assertRaises(ValueError):
                schedule.advance(layout,dict(seen=seen))
        with self.assertRaises(ValueError):
            schedule.advance(dict(layout,policy=dict(p,root=[99999]*6)))

    def test_terms(self):
        with closing(atlas.connect()) as db:
            def run(key):
                return terms.evaluate(db,'term:'+key)['value']
            for key,price,cost,needed in [('6',280,284,1),('7',532,536,1),('6joint',282,282,0)]:
                w=run('break'+key)
                self.assertEqual((w['loss']['free'],w['loss']['expanded'],w['interrupt']['expanded']),
                                 (price,cost,needed))
            self.assertEqual(run('head-swap'),schedule.profile(run('swap'),P))
            self.assertEqual(run('head-exception')['raw'],{'a':0,'b':0})
            self.assertEqual(run('hierarchy'),read('hierarchy')['boundary']['deep'])
            self.assertEqual(run('first-site'),dict(ask=55817,paid=0))
            self.assertEqual(run('next-site'),dict(ask=55841,paid=1))
            self.assertEqual(run('physical'),dict(answers=[0,0,0],paid=4))


if __name__=='__main__':
    unittest.main()
