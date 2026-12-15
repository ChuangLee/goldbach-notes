"""Check role isolation, optimal panels and the compiled probe independently."""
from itertools import combinations
from pathlib import Path
import json
from random import Random
import unittest

import higher
from panel import plan
import review


class Panels(unittest.TestCase):
    def test_menu(self):
        w=['a','b','c','d']
        t=[['x',[0,0,1,1]],['y',[0,1,0,1]],['z',w,10]]
        self.assertEqual(plan(dict(worlds=w,tests=t))['calls'],1)
        self.assertEqual(plan(dict(worlds=w,tests=t,peak=1))['calls'],2)
        self.assertEqual(plan(dict(worlds=w,tests=t+[['less',w,5]],minimize_load=True))['load'],5)
        self.assertFalse(plan(dict(worlds=w,tests=t[:1]))['complete'])
        for a in w:
            self.assertEqual(plan(dict(worlds=w,tests=t,peak=1,against=a))['calls'],2)
        self.assertEqual(plan(dict(worlds=w,tests=t,peak=0))['tied'],[w])
        self.assertEqual(plan(dict(worlds=w,tests=t[:1]))['tied'],[['a','b'],['c','d']])
        for d in [dict(worlds=[]),dict(tests=t+t),dict(tests=[['x',[0]]]),
                  dict(peak=-1),dict(against='foreign')]:
            with self.assertRaises(ValueError):
                plan(dict(dict(worlds=w,tests=t),**d))

    def test_brute(self):
        rng=Random(49)
        for _ in range(100):
            w=list('abcdef')
            t=[[str(i),[rng.randrange(3) for _ in w]] for i in range(7)]
            for goal in [None,'a','e']:
                args=dict(worlds=w,tests=t)
                if goal:
                    args['against']=goal
                out=plan(args)
                def separates(q):
                    return {(i,j) for i,j in combinations(range(len(w)),2)
                            if (not goal or goal in (w[i],w[j])) and
                            any(t[a][1][i]!=t[a][1][j] for a in q)}
                allpairs=separates(range(7))
                best=next(k for k in range(8) if any(separates(q)==allpairs
                          for q in combinations(range(7),k)))
                self.assertEqual(out['calls'],best)
                prices=[rng.randrange(5) for _ in t]
                pay=plan(dict(args,tests=[row+[p] for row,p in zip(t,prices)],minimize_load=True))
                self.assertEqual(pay['calls'],best)
                self.assertEqual(pay['load'], min(sum(prices[i] for i in q)
                                 for q in combinations(range(7),best) if separates(q)==allpairs))
                self.assertEqual(separates([int(r['name']) for r in out['selected']]),allpairs)

    def test_exchange(self):
        names=list("abc")
        choices=[list(s) for i in range(1,4) for s in combinations(names,i)]
        laws={}
        for mask in range(1,1<<len(choices)):
            f=higher.law([s for i,s in enumerate(choices) if mask>>i&1],names)
            laws[str(f)]=f
        self.assertEqual(len(laws),18)
        for f,g in combinations(laws.values(),2):
            out=higher.probe(f,g)
            def contains(a,s):
                return any(set(s)<=set(t) for t in a['minimal'])
            best=next(s for s in choices if contains(f,s)!=contains(g,s))
            self.assertEqual(out['columns'],max(2,len(best)))
            self.assertEqual(len(out['face']),len(best))
            result=[higher.evaluate(higher.substitute(a,out['rules'],'across'),out['test'])
                    for a in [f,g]]
            self.assertEqual(result,out['answers'])
            self.assertNotEqual(*result)
        self.assertTrue(higher.probe(f,f)['equal'])
        for a in [higher.law([]),higher.law([[]],names),higher.law([['a']])]:
            with self.assertRaises(ValueError):
                higher.probe(f,a)

    def test_roles(self):
        d=dict(question='seed',claim='claim',test='case',proof='SPOILER')
        for r,v in [('invent','seed'),('prior','claim'),('attack','claim'),('transfer','case')]:
            data=review.brief(d,r)
            self.assertEqual(data['input'],v)
            self.assertNotIn('SPOILER',json.dumps(data))
        with self.assertRaises(ValueError):
            review.brief({},'invent')
        cards=review.main([])
        self.assertTrue(cards)
        root=Path(__file__).resolve().parents[2]
        for row in cards:
            result=review.main([row['id']])
            for role in review.ROLES:
                self.assertTrue(review.main([row['id'],role])['input'])
            for key in ('proof','priority','use'):
                for filename in result[key][2:]:
                    self.assertTrue((root/filename).is_file(),filename)
            for k in result['leads']:
                self.assertTrue(review.main([k]))
