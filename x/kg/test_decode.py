"""Independently compute the depth by exhaustive tables on small instances."""
from functools import lru_cache
from itertools import product
from random import Random
import unittest

import decode
import minimax
import observer


def exact(rows,y):
    @lru_cache(None)
    def visit(s):
        if len({y[i] for i in s})==1:
            return 0
        best=len(rows)
        for j in range(len(rows[0])):
            a=tuple(i for i in s if rows[i][j])
            b=tuple(i for i in s if not rows[i][j])
            if a and b:
                best=min(best,1+max(visit(a),visit(b)))
        return best
    return visit(tuple(range(len(y))))


def verify(proof,rows,y):
    known=[]
    for rec in proof:
        op,*a=rec
        if op=='labels':
            assert len(set(y[i] for i in a))==len(a)
            known.append((set(a),(len(a)-1).bit_length()))
        elif op=='pack':
            assert all(y[i]!=y[a[0]] for i in a[1:])
            assert all(sum(rows[i][j]!=rows[a[0]][j] for i in a[1:])<=1 for j in range(len(rows[0])))
            known.append((set(a),len(a)-1))
        else:
            assert op=='all'
            cores=[known[i] for i in a]
            for j in range(len(rows[0])):
                assert any(len({rows[i][j] for i in c})==1 for c,d in cores)
            known.append((set.union(*(c for c,d in cores)),1+min(d for c,d in cores)))
    return known[-1][1] if known else 0


def check(rows,y):
    groups=[sum(1<<i for i,v in enumerate(y) if v==t) for t in sorted(set(y))]
    cols=[sum(1<<i for i,r in enumerate(rows) if r[j]) for j in range(len(rows[0]))]
    plan,d,fail=minimax.Solver(cols,groups).plan()
    assert verify(minimax.export(fail,list(range(len(y)))),rows,y)==d==exact(rows,y)
    for i,row in enumerate(rows):
        p=plan
        while isinstance(p,list):
            j,a,b=p
            p=a if row[j] else b
        assert sorted(set(y))[p]==y[i]


class Depth(unittest.TestCase):
    def test_binary(self):
        for y in product(range(2),repeat=8):
            check(list(product(range(2),repeat=3)),y)
        check([[]],[0])
        with self.assertRaises(ValueError):
            minimax.Solver([0],[1,2])

    def test_random(self):
        rng=Random(304)
        for _ in range(100):
            n=rng.randrange(1,14)
            k=rng.randrange(4,10)
            rows=[[(s>>j)&1 for j in range(k)] for s in rng.sample(range(1<<k),n)]
            check(rows,[rng.randrange(5) for i in rows])

    def test_insertions(self):
        rng=Random(232)
        xs=[{j for j in range(3) if v>>j&1} for v in range(8)]
        for _ in range(70):
            groups=[rng.sample(xs,rng.randrange(9)) for j in range(4)]
            menu=observer.Menu(groups)
            data=decode.Table(menu).compile()
            rows=[[int(all(h&(s|b) for h in cuts)) for b in xs for cuts in menu.layers] for s in xs]
            y=[tuple(any(p<=s for p in g) for g in groups) for s in xs]
            assert data['worst']==exact(rows,y)
            for v,s in zip(y,xs):
                replay=decode.apply(menu.layers,data['tree'],s)
                self.assertLessEqual(len(replay['reads']),data['worst'])
                self.assertEqual(v,tuple(replay['answers'].values()))

    def test_transport(self):
        table=decode.Table(observer.Menu([[[1,2]],[[1],[2]]]))
        table.transport([1,0])
        other=decode.Table(observer.Menu([[[1]],[[2]]]))
        for p in ([0,0],[1],[1,0]):
            with self.assertRaises(ValueError):
                other.transport(p)


if __name__=='__main__':
    unittest.main()
