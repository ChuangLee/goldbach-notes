"""Compare with all subsets of primitive tests, including mixed monotone goals."""
from itertools import combinations,product
from random import Random
import unittest

import blind
import visibility


def powers(domain):
    return [frozenset(a for a,b in zip(domain,bits) if b)
            for bits in product(range(2),repeat=len(domain))]


class TestVisibility(unittest.TestCase):
    def test_exhaustive(self):
        random=Random(519)
        for i in range(65):
            sets=powers('abcd')
            old=random.sample(sets,random.randint(0,6))
            goals={str(j):random.sample(sets,random.randint(0,5)) for j in range(3)}
            job=dict(old=[sorted(t) for t in old],
                     tasks={k:[sorted(t) for t in v] for k,v in goals.items()})
            p=blind.run(dict(op='visibility',args=[job]))
            def reads(g,s):
                return tuple(t<=s for t in g)
            def field(k,s):
                return any(t<=s for t in goals[k])
            pairs=[(a,b) for a,b in combinations(sets,2) if reads(old,a)==reads(old,b)]
            gaps=[]
            for k in goals:
                diff=[(a,b) for a,b in pairs if field(k,a)!=field(k,b)]
                gaps+=diff
                assert all(all(reads(old,a-v)==reads(old,b-v) for v in sets) for a,b in diff)
                must=any(all(reads(old,a|v)==reads(old,b|v) for v in sets) for a,b in diff)
                self.assertEqual(p['tasks'][k]['kind'],'absent' if must else 'extension' if diff else 'now')
            opt=next(r for r in range(5) if any(all(reads(q,x)!=reads(q,y) for x,y in gaps)
                                                   for q in combinations(sets,r)))
            self.assertEqual(opt,p['summary']['minimum'])
            for v in sets:
                answers=[list(reads(old,v)),list(reads(list(map(set,p['extra'])),v))]
                self.assertEqual(blind.run(dict(op='uncover',args=[p,answers])),{k:field(k,v) for k in goals})

    def test_interface(self):
        for job in [dict(old=1,tasks={}),dict(old=[],tasks={'a':[1]}),dict(old=[],tasks=[])]:
            with self.assertRaises(ValueError):
                visibility.solve(job)
        task=dict(old=[['x'],['x','y']],tasks={'x':[['x']],'y':[['y']]})
        r=visibility.solve(task)
        self.assertEqual(r['summary']['minimum'],1)
        with self.assertRaises(ValueError):
            visibility.decode(r,[[True,False],[0]])


if __name__=='__main__':
    unittest.main()
