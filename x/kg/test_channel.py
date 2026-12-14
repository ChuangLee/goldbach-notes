"""Independent finite rivals: every small graph and all adaptive questions."""
from itertools import product,combinations
from functools import lru_cache
from math import prod
import unittest

import channel
import inquire


class Channel(unittest.TestCase):
    def test_partition(self):
        rows=[[0,3],[0,3],[3,0],[0,0],[0,0]]
        w=[3,4,5,1,2]
        b=channel.partition(dict(rows=rows,weights=w))
        self.assertEqual(b['classes'],[0,0,1,2,2])
        self.assertEqual((b['fixed'],b['loss']),(2,23))
        self.assertEqual(channel.book([0,0],[1,1])['codes'],[''])
        for i,j in combinations(range(len(rows)),2):
            self.assertEqual(rows[i]==rows[j],b['classes'][i]==b['classes'][j])
        for p in [dict(rows=[]),dict(rows=[[1],[1,1]]),dict(rows=[[2]],weights=[0])]:
            with self.assertRaises(ValueError):
                channel.partition(p)

    def test_code_against_all_splits(self):
        @lru_cache(None)
        def best(w):
            if len(w)<2:
                return 0
            return sum(w)+min(best(tuple(x for i,x in enumerate(w) if (s>>i&1)==1))+
                              best(tuple(x for i,x in enumerate(w) if (s>>i&1)==0))
                              for s in range(1,1<<(len(w)-1)))
        for w in product([1,2,4],repeat=5):
            b=channel.book(range(5),w)
            self.assertEqual(b['loss'],best(w))
            for x,y in combinations(b['codes'],2):
                self.assertFalse(x.startswith(y) or y.startswith(x))

    def test_fair_against_every_question(self):
        for n in range(1,5):
            pairs=list(combinations(range(n),2))
            worlds=list(product(range(2),repeat=n))
            questions=inquire.Questions(worlds)
            for mask in range(1<<len(pairs)):
                edges={p for j,p in enumerate(pairs) if mask>>j&1}
                g=[sum(1<<(a^b^v) for a,b in edges if v in (a,b)) for v in range(n)]
                labels=[]
                loss=0
                model=channel.optimize(g)
                for bits in worlds:
                    pair=tuple(i for i,v in enumerate(bits) if v)
                    label=pair if pair in edges else ()
                    labels.append(label)
                    found,trace=channel.inspect(g,bits.__getitem__,model['order'],True)
                    self.assertEqual(tuple(found),label)
                    self.assertEqual(len({i for i,x in trace}),len(trace))
                    loss+=len(trace)
                self.assertEqual(loss,model['loss'])
                self.assertEqual(loss,questions.compile(labels)['loss'])
                self.assertEqual(loss,questions.compile(list(map(bool,labels)))['loss'])

    def test_threshold_against_all_adaptive_trees(self):
        # A first positive site is supplied. The problem is now: exactly one
        # further positive site, and it is in the given subset.
        for n in range(1,6):
            rows=list(product(range(2),repeat=n))
            q=inquire.Questions(rows)
            for p,d in [(1,10),(1,3),(1,2),(2,3),(9,10)]:
                w=[prod(p if v else d-p for v in r) for r in rows]
                for a in range(n+1):
                    g=[((1<<a)-1)<<1]+[1]*a+[0]*(n-a)
                    labels=[int(sum(r)==1 and sum(r[:a])==1) for r in rows]
                    loss=0
                    for i,row in enumerate(rows):
                        pair,trace=channel.inspect(g,(1,*row).__getitem__,adapt=True,probability=(p,d))
                        self.assertEqual(bool(pair),bool(labels[i]))
                        loss+=w[i]*(len(trace)-bool(a))
                    self.assertEqual(loss,q.compile(labels,w)['loss'],(n,a,p,d))

    def test_invalid_mask(self):
        for g in [[],[1],[4],[2,0],[-1],[1.0]]:
            with self.assertRaises(ValueError):
                channel.optimize(g)
