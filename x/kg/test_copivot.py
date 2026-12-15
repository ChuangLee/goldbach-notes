"""Exhaustive independent profiles, trigger synthesis and raw provenance."""
from itertools import combinations
from random import Random
import unittest

import blind
import copivot
import horizon
import observer


def sets(values):
    return [frozenset(t) for k in range(len(values)+1) for t in combinations(values,k)]


def brute(tasks,x,points,banned=()):
    def score(c):
        return {k for k,f in tasks.items() if any(set(t)<=c for t in f)}
    seen=set()
    for c in points:
        if x not in c and not any(set(b)<=c|{x} for b in banned):
            seen.update(sets(score(c|{x})-score(c)))
    return seen


class Joint(unittest.TestCase):
    def test_profile(self):
        r=Random(57151)
        atoms=list('abcde')
        points=sets(atoms)
        for count in range(110):
            tasks={str(i):[sorted(r.choice(points)) for _ in range(r.randrange(8))]
                   for i in range(6)}
            banned=[sorted(r.choice(points[1:])) for _ in range(r.randrange(5))]
            trial=copivot.solve(dict(tasks=tasks,forbidden=banned))
            for x,report in trial['changes'].items():
                truth=brute(tasks,x,points,banned)
                if not report['available']:
                    self.assertFalse(truth)
                    continue
                implied=set()
                for row in report['maximal']:
                    implied.update(sets(row['flip']))
                    self.assertIn(frozenset(row['flip']),brute(tasks,x,[set(row['on'])],banned))
                self.assertEqual(truth,implied)
                nonfaces=[set(s) for s in sets(report['groups']) if s not in truth
                          and all(s-{v} in truth for v in s)]
                self.assertEqual(copivot.ordered(nonfaces),[g['group'] for g in report['holes']])
                for g in report['holes']:
                    for v,context in g['remove'].items():
                        self.assertIn(frozenset(g['group'])-{v},brute(tasks,x,[set(context)],banned))
                    for evidence in g['blocked']:
                        c=set(evidence['on'])
                        if 'conflict' in evidence:
                            self.assertLessEqual(set(evidence['conflict']),c|{x})
                        else:
                            k=evidence['already']
                            self.assertIn(evidence['via'],tasks[k])
                            self.assertLessEqual(set(evidence['via']),c)

    def test_all_families(self):
        # Every nontrivial antichain on four labels, with both constructors.
        num=0
        labels=sets(list('pqrs'))[1:]
        for mask in range(1,1<<len(labels)):
            family=[v for i,v in enumerate(labels) if mask>>i&1]
            if any(a<b or b<a for a,b in combinations(family,2)):
                continue
            num+=1
            for single in [False,True]:
                payload=dict(maximal=copivot.ordered(family),single=single)
                p=blind.run(dict(op='replica',args=[payload]))
                goals=p['tasks']
                got=brute(goals,'x',sets(p['background']))
                self.assertEqual(got,{s for v in family for s in sets(v)})
                cost=len(p['background'])
                if single:
                    self.assertEqual(cost,len(family)-1)
                    self.assertTrue(all(sum('x' in t for t in f)==1 for f in goals.values()))
                else:
                    self.assertGreaterEqual(copivot.capacity(cost),len(family))
                    if cost:
                        self.assertLess(copivot.capacity(cost-1),len(family))
        self.assertEqual(num,166)

    def test_three(self):
        f={'p':[['x','b']],'q':[['x','a']],'r':[['x'],['a','b']]}
        profile=blind.run(dict(op='copivot',args=[dict(tasks=f)],param='x'))
        self.assertEqual(profile['summary']['minimal_impossible'],{'3':1})
        triple=profile['exceptions'][0]
        self.assertEqual(triple['blocked'],[dict(on=['a','b'],already='r',via=['a','b'])])
        self.assertEqual(triple['group'],['p','q','r'])
        for value in [dict(maximal=[['a'],['a','b']]),dict(maximal=[]),
                      dict(maximal=[['x']],single=1)]:
            with self.assertRaises(ValueError):
                copivot.replica(value)
        with self.assertRaises(ValueError):
            copivot.solve(dict(tasks=f),'z')
        with self.assertRaises(ValueError):
            copivot.solve(dict(tasks=f,forbidden=[[]]))

    def test_approved_before_minimizing(self):
        # L is (b OR t). A live cut admits only t. The unapproved b is
        # already available, so naive local minimization would return true.
        model=dict(rules=[],notes={},instance_routes=[],conflicts=[],presets={'project':['o:b']})
        rev={k:dict(parents=links,kind=op,st='o') for k,links,op in
             [('R0',[],'R'),('L',['R0'],'O'),('b',['L'],'L'),('t',['L'],'L')]}
        self.assertEqual(observer.branches((model,rev,[[1,['t']]])),{'rev:L':[['o:t']]})

    def test_unnamed_source(self):
        entries={'term:x':['term:x','branches',['rev:R0']],
                 'term:y':['term:y','census',['rev:R0']],
                 'term:z':['term:z','missing',['rev:Q']],
                 'term:f':['term:f','join',['term:y'],None,None,None,['term:x']]}
        paths={k:'x/kg/terms/X%d.jsonl'%i for i,k in enumerate(entries)}
        first=horizon.dependencies(entries,paths,external=False)
        second=horizon.dependencies(entries,paths)
        self.assertFalse(set(first['term:x'])&set(first['term:f']))
        self.assertEqual(set(second['term:x'])&set(second['term:f']),{'rev:R0','dataset:x/rev'})
        self.assertEqual(set(second['term:z'])&set(second['term:f']),{'dataset:x/rev'})
        self.assertEqual(second['term:f']['rev:R0'],['term:f','term:y','rev:R0'])


if __name__=='__main__':
    unittest.main()
