"""Cross-check all small monotone questions, not just the selected tree."""
from collections import Counter
from functools import lru_cache
from itertools import product
from random import Random
import unittest

import ordered


def exact(labels,weights,h,kind):
    if kind=='direct':
        columns=list(zip(*labels))
    else:
        columns=list(product((0,1),repeat=len(labels)))
        if kind=='order':
            columns=[c for c in columns if all(not (c[i]>c[j] and all(x<=y for x,y in zip(a,b)))
                for i,a in enumerate(labels) for j,b in enumerate(labels))]
    @lru_cache(None)
    def price(rows,d):
        if len(rows)==1:
            return 0
        if len(rows)>2**d:
            return float('inf')
        best=float('inf')
        for c in columns:
            yes=tuple(i for i in rows if c[i])
            no=tuple(i for i in rows if not c[i])
            if yes and no:
                best=min(best,price(yes,d-1)+price(no,d-1))
        return sum(weights[i] for i in rows)+best
    return price(tuple(range(len(labels))),h)


class Order(unittest.TestCase):
    def test_every_binary_question(self):
        rng=Random(473)
        xs=list(product((0,1),repeat=4))
        for i in range(55):
            n=rng.randrange(1,8)
            labels=rng.sample(xs,n)
            w=[rng.randrange(1,99) for _ in labels]
            m=ordered.Labels(labels,w)
            for h in {(n-1).bit_length(),rng.randrange(n),n-1}:
                for kind in ('direct','order','all'):
                    optimum=exact(labels,w,h,kind)
                    def go():
                        if kind=='all':
                            return ordered.bounded(w,h)
                        p=m.plan(h,direct=kind=='direct')
                        reduced=ordered.share(m,p['tree'])
                        for i in range(n):
                            k,a=ordered.run(reduced['tree'],lambda b:bool(b>>i&1))
                            self.assertEqual((k,len(a)),(i,p['lengths'][i]))
                        return p['loss']
                    if optimum==float('inf'):
                        self.assertRaises(ValueError,go)
                    else:
                        self.assertEqual(go(),optimum)

    def test_population(self):
        data={'z':[[2,3],[1],[1,7]],'t':[[3],[2,4]],'a':[[]],'n':[]}
        expected=Counter()
        for x in product((0,1),repeat=4):
            a={i+1 for i,v in enumerate(x) if v}
            expected[tuple(int(any(set(p)<=a for p in g)) for g in data.values())]+=1
        pop=ordered.population(data,list(data))
        self.assertEqual(pop['atoms'],4)
        self.assertEqual(dict(zip(map(tuple,pop['labels']),pop['weights'])),expected)
        self.assertRaises(ValueError,ordered.population,data,['t','t'])
        self.assertRaises(ValueError,ordered.population,data,['b'])

    def test_cursor(self):
        data=ordered.population([[[2,3]],[[2],[3]],[[1,4],[2,3]]])
        args=dict(options={'cap':3,'share':True})
        for label in data['labels']:
            state=ordered.reply(data,args)
            while not state['done']:
                for j,val in state['known']:
                    self.assertEqual(val,label[int(j)])
                b=any(all(label[int(k)] for k in p) for p in state['any_of'])
                bits=state['bits']+[int(b)]
                self.assertRaises(ValueError,ordered.reply,data,dict(args,bits=bits))
                state=ordered.reply(data,dict(args,bits=bits,book=state['book']))
            self.assertEqual([v for _,v in state['known']],label)
            self.assertRaises(ValueError,ordered.reply,data,dict(args,bits=bits+[0],book=state['book']))
            changed=dict(data,order=list(reversed(data['order'])))
            self.assertRaises(ValueError,ordered.reply,changed,dict(args,bits=bits,book=state['book']))

    def test_coloring_needs_more_than_clique(self):
        edges=[1<<((k-1)%5)|1<<((k+1)%5) for k in range(5)]
        parts,clique=ordered.coloring(edges)
        self.assertEqual((len(parts),len(clique)),(3,2))
        self.assertEqual(sorted(sum(parts,[])),list(range(5)))
        for group in parts:
            self.assertFalse(any(edges[i]>>j&1 for i in group for j in group))

    def test_domain(self):
        for data in ([],[[2]],[[0],[0]],[[1],[0,1]]):
            self.assertRaises(ValueError,ordered.Labels,data,[1]*len(data))
        a={'labels':[[0],[1]],'weights':[2,1]}
        for opts in ({'cap':False},{'share':True,'direct':True},{'cap':0},{'uniform':1}):
            self.assertRaises(ValueError,ordered.solve,a,opts)
        self.assertRaises(ValueError,ordered.share,ordered.Labels(a['labels'],a['weights']),[1,1,0])
        self.assertRaises(ValueError,ordered.run,[1,1,0],lambda k:1)


if __name__=='__main__':
    unittest.main()
