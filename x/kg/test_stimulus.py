"""Direct adaptive trees and all initial worlds for small conjunction menus."""
from functools import lru_cache
from itertools import combinations
import unittest

import blind
import stimulus


def adaptive(n,edges):
    # No assumption about singleton exposure here. Minimax over all adaptive
    # continuations from every cell of the free initial response.
    allworlds=range(1<<n)
    codes=[sum(1<<i for i,e in enumerate(edges) if e&x==e) for x in allworlds]
    def partition(worlds,d):
        out={}
        for x in worlds:
            out.setdefault(codes[x|d],[]).append(x)
        return list(map(tuple,out.values()))
    @lru_cache(None)
    def solve(worlds):
        if len(worlds)<2:
            return 0,0
        rounds=pins=10**6
        for d in range(1,(1<<n)-1):
            parts=partition(worlds,d)
            if len(parts)<2:
                continue
            lower=[solve(group) for group in parts]
            rounds=min(rounds,1+max(r for r,_ in lower))
            pins=min(pins,d.bit_count()+max(v for _,v in lower))
        return rounds,pins
    return tuple(map(max,zip(*(solve(c) for c in partition(allworlds,0)))))


def menu(n,code):
    return [j for j in range(1,1<<n) if code>>(j-1)&1]


def labels(n,edges):
    return [[str(i) for i in range(n) if e>>i&1] for e in edges]


def check(n,edges):
    old=labels(n,edges)
    plan=blind.run(dict(op='stimulus',args=[dict(old=old)]))
    costs=plan['summary']
    assert adaptive(n,edges)==(costs['old_minimum_rounds'],costs['old_total_lower'])
    return plan


def observe(plan,world):
    return [[set(e)<=world.union(d) for e in plan['menu']] for d in [[],*plan['contexts']]]


class Stimulus(unittest.TestCase):
    def test_all_three(self):
        for n in range(1,4):
            for i in range(1<<(2**n-1)):
                edges=menu(n,i)
                if any(not any(e>>k&1 for e in edges) for k in range(n)):
                    continue
                plan=check(n,edges)
                for w in labels(n,range(1<<n)):
                    result=blind.run(dict(op='identify',args=[plan,observe(plan,set(w))]))
                    self.assertEqual({k for k,v in result['atoms'].items() if v},set(w))

    def test_mixed(self):
        for n in range(1,4):
            for i in range(1<<(2**n-1)):
                old=menu(n,i)
                unseen=[str(k) for k in range(n) if not any(e>>k&1 for e in old)]
                if not unseen:
                    continue
                for limit in (2,3):
                    plan=stimulus.solve(dict(old=labels(n,old),unseen=unseen),limit)
                    costs=plan['summary']
                    for k in range(costs['extra']+1):
                        for added in combinations(range(1,1<<n),k):
                            steps,price=adaptive(n,old+list(added))
                            if steps<=limit:
                                self.assertEqual(k,costs['extra'])
                                self.assertLessEqual(costs['total_lower'],price)

    def test_singletons(self):
        v=blind.run(dict(op='visibility',args=[dict(old=[['x','y']],tasks={
            'g':[['x','u'],['v']], 'none':[], 'always':[[]]})]))
        plan=stimulus.solve(v)
        for w in range(16):
            world={v for i,v in enumerate('xyuv') if w>>i&1}
            t=observe(plan,world)
            self.assertEqual(stimulus.read(plan,t)['tasks'],
                {'g':{'x','u'}<=world or 'v' in world,'none':False,'always':True})
        t[0][0]=False
        self.assertRaises(ValueError,stimulus.read,plan,t)
        self.assertRaises(ValueError,stimulus.read,plan,t[:-1])
        for bad in (False,0,1,'2'):
            self.assertRaises(ValueError,stimulus.solve,v,bad)
        self.assertRaises(ValueError,stimulus.solve,{'old':[['a']],'unseen':['a']})
        self.assertEqual(stimulus.solve({'old':[[],['a'],['a']]})['contexts'],[])


if __name__=='__main__':
    unittest.main()
