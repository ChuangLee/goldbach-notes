"""Check report bounds and the exact solver against all underlying worlds."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from random import Random
import unittest

import blind
import independent


def enumerate_all(data):
    caps,known,k,U=independent.system(data)
    ab=defaultdict(list)
    for xs in product(*(range(h+1) for h in caps)):
        y=independent.apply(U,xs)
        ab[tuple(y[j] for j in sorted(known))].append((xs[k],tuple(y)))

    @lru_cache(None)
    def worst(states,q):
        values=[t for t,y in states]
        best=max(values)-min(values)
        if q and best:
            for j in range(len(caps)):
                children=defaultdict(list)
                for t,y in states:
                    children[y[j]].append((t,y))
                if len(children)>1:
                    best=min(best,max(worst(tuple(child),q-1) for child in children.values()))
        return best
    return [max(worst(tuple(states),q) for states in ab.values())
            for q in range(1+len(caps)-len(known))]


class Freedom(unittest.TestCase):
    def check(self,spec,exact):
        c,k,t,U=independent.system(spec)
        real=enumerate_all(spec)
        report=blind.run(dict(op='freedom',args=[spec]))
        def at(A,i):
            return A[i] if i<len(A) else 0
        if exact:
            opt=blind.run(dict(op='freedom',param='exact',args=[spec]))
            self.assertEqual(real,[at(opt['diameter'],i) for i in range(len(real))])
        for i,d in enumerate(real):
            lo=at(report['lower']['diameter'],i)
            hi=at(report['upper']['diameter'],i)
            self.assertTrue(lo<=d<=hi)
            fixed=report['lower']['order'][:i]
            A,B=independent.rivals(spec,report,fixed)
            left=independent.apply(U,A)
            right=independent.apply(U,B)
            self.assertTrue(all(left[j]==right[j] for j in k|set(fixed)))
            self.assertEqual(A[t]-B[t],lo)

    def test_general(self):
        r=Random(8251)
        for _ in range(100):
            n=r.randint(1,6)
            known=[j for j in range(n) if r.randrange(2)]
            exact=r.randrange(3)>0
            U=[[(int(i==j) if i>=j or (exact and i not in known) else r.randrange(-2,3))
                for j in range(n)] for i in range(n)]
            self.check(dict(caps=[r.randrange(3) for i in range(n)],target=r.randrange(n),
                            matrix=U,known=known),exact)

    def test_posets(self):
        self.check(dict(matrix='subsets',known=[0,1,2,4],caps=[1]*8),False)
        self.check(dict(matrix='subsets',known=[0,1,2],caps=[2,1,2,1]),True)
        self.check(dict(matrix='divisors',known=[0,1,2],caps=[1,2,3,0,2,1,1]),True)
        data=dict(matrix='divisors',known=list(range(10)),caps=[4,0,2,0,2,0,2,0,3,0,2,0,0,0,2,0,1,0,0])
        self.assertEqual([4,3,1,0],independent.exact(data)['diameter'])
        for d in (dict(caps=[-1]),dict(matrix='subsets'),dict(matrix=[[1]]),dict(known=[0,0])):
            with self.assertRaises(ValueError):
                independent.solve({**data,**d})
        with self.assertRaises(ValueError):
            independent.exact(dict(data,known=[]))
        with self.assertRaises(ValueError):
            independent.exact(data,limit=1)


if __name__=='__main__':
    unittest.main()
