"""Direct enumeration of ALL worlds, questions, and branch membership filters."""
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
from random import Random
import json,unittest

import blind
import filters
import intervene
import withdraw


def subsets(xs):
    return [frozenset(k for k,b in zip(xs,bits) if b)
            for bits in product([0,1],repeat=len(xs))]


def initial(B,w):
    return sorted(set().union(*(B[i] for i in w)))


def queries(S,active,channel,D):
    return any(i in channel and S[i].isdisjoint(D) for i in active)


def decode(result,w):
    S=list(map(set,result['supports']))
    obs=[initial(result['branches'],w)]
    if 'plan' in result:
        for t in result['plan']:
            obs.append([queries(S,w,result['filters'][k] if k is not None else w,D)
                        for k,D in t['asks']])
    else:
        obs.append([queries(S,w,result['filters'][k] if k is not None else w,D)
                    for i,k,D in result['isolated']])
    return blind.run(dict(op='routes',args=[result,obs]))


def truth(S,B,worlds,channels,width):
    pairs=[(a,b) for a,b in combinations(worlds,2) if initial(B,a)==initial(B,b)]
    D=[u for u in subsets(sorted(set().union(*S))) if len(u)<=width]
    def hit(f):
        return frozenset(i for i,(a,b) in enumerate(pairs)
                         if any(queries(S,a,f,d)!=queries(S,b,f,d) for d in D))
    missing=frozenset(range(len(pairs)))-hit(set(range(len(S))))
    effects={hit(f)&missing for f in channels}
    @lru_cache(None)
    def mincount(rem):
        if not rem:
            return 0
        return min((1+mincount(rem-e) for e in effects if min(rem) in e),default=999)
    return mincount(missing)


class TestIntervene(unittest.TestCase):
    def test_exhaustive(self):
        rng=Random(5118)
        for _ in range(54):
            atoms=list('abcde')[:rng.randint(2,5)]
            families=[set(x) for x in combinations(atoms,rng.randint(1,len(atoms)-1))]
            rng.shuffle(families)
            sets=families[:rng.randint(1,5)]
            tags=[k for k in subsets('uvw') if k]
            given={b:[] for b in 'uvw'}
            for s in sets:
                for b in rng.choice(tags):
                    given[b].append(sorted(s))
            S,B=withdraw.menu(given)
            worlds=sorted({frozenset(i for i,s in enumerate(S) if s<=u) for u in subsets(atoms)},
                          key=withdraw.ordered)
            labels=sorted(set(tuple(sorted(b)) for b in B))
            channels=[[i for i,b in enumerate(B) if tuple(sorted(b)) in t] for t in subsets(labels)]
            exact=[truth(S,B,worlds,channels,k) for k in range(len(atoms)+1)]
            for k,value in enumerate(exact):
                plan=blind.run(dict(op='filters',args=[given],param=k))
                head=plan['summary']
                if head['impossible']:
                    self.assertGreaterEqual(value,999)
                else:
                    self.assertLessEqual(head['filters_lower'],value)
                if head['filters_upper'] is not None:
                    self.assertLessEqual(value,head['filters_upper'])
                    self.assertGreaterEqual(head['calls_upper'],head['calls_lower'])
                    for w in worlds:
                        self.assertEqual(decode(plan,w),sorted(w))
            for mode in ('single','signed','cells'):
                r=blind.run(dict(op='intervene',args=[given],param=dict(filters=mode)))
                h=r['summary']
                self.assertEqual(h['worlds'],len(worlds))
                if mode=='cells':
                    self.assertEqual(h['minimum'],next(k for k,v in enumerate(exact) if v<999))
                for k in range(h['root']+1):
                    expected=truth(S,B,worlds,r['filters'].values(),k)
                    got=[len(row['open']) for row in r['prices'] if row['width']<=k]
                    if not got:
                        self.assertGreaterEqual(expected,999)
                    else:
                        self.assertEqual(got[-1],expected)
                for w in worlds:
                    self.assertEqual(decode(r,w),sorted(w))

    def test_tree(self):
        groups=json.loads((Path(__file__).resolve().parents[2]/'experiments/X51/proof-input.json').read_bytes())
        s=intervene.plan(groups,dict(filters='signed'))
        a=filters.solve(groups,8)
        self.assertEqual(s['summary']['root'],56)
        self.assertEqual(s['summary']['minimum'],8)
        self.assertEqual([a['summary'][k] for k in ('calls_lower','calls_upper','filters_lower','filters_upper')],[73,73,7,7])
        self.assertTrue(filters.solve(groups,7)['summary']['impossible'])
        for A in s['root_rival']['active']+s['rival']['active']:
            self.assertEqual(decode(a,set(A)),A)
        with self.assertRaises(ValueError):
            filters.decode(a,[[],[True]*73])
        with self.assertRaises(ValueError):
            intervene.plan(groups,dict(filters='x'))


if __name__=='__main__':
    unittest.main()
