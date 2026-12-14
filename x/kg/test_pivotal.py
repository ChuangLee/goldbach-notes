"""Enumerate action words without cuts. Test all monotone four-bit answers."""
from itertools import combinations,product
import unittest

import balance
import pivotal


def masks(n):
    return [frozenset(i for i in range(n) if x>>i&1) for x in range(1<<n)]


def antichains(states):
    def visit(a,pool):
        yield a
        for j,x in enumerate(pool):
            yield from visit(a+[x],[y for y in pool[j+1:] if not x<=y and not y<=x])
    return visit([],states)


def relabel(keys):
    seen={}
    return {x:seen.setdefault(k,len(seen)) for x,k in keys.items()}


def abstract(n,paths):
    states=masks(n)
    out={s:any(p<=s for p in paths) for s in states}
    classes=relabel({s:tuple(out[s|v] for v in states) for s in states})
    yield classes
    for _ in range(n):
        # Any paid word has a first erase, preceded by a set of free additions.
        classes=relabel({s:(classes[s],*(classes[(s|v)-{i}] for v in states for i in range(n)))
                         for s in states})
        yield classes


def check_small():
    states=masks(4)
    total=pairs=steps=0
    for paths in antichains(states):
        m=pivotal.Memory(paths)
        total+=1
        levels=list(abstract(4,paths))
        observed=m.count()['levels']
        for t,g in enumerate(levels):
            size=len(set(g.values()))
            assert m.size(t)==size
            assert observed[min(t,len(observed)-1)][1]==size
            codes={}
            for s in states:
                a=s&m.atoms
                key=m.rank(a,t)
                assert codes.setdefault(g[s],key)==key
                assert m.unrank(key,t)==m.close(a,t)
                packet=m.pack(a,t)
                for op,x in product(['add','erase'] if t else ['add'],sorted(m.atoms)):
                    w=m.step(packet,[op,x])
                    target=a|{x} if op=='add' else a-{x}
                    assert w==m.pack(target,t-int(op=='erase'))
                    steps+=1
            assert set(codes.values())==set(range(size))
        for a,b in combinations(states,2):
            t=next((k for k,g in enumerate(levels) if g[a]!=g[b]),None)
            witness=m.witness(a&m.atoms,b&m.atoms)
            assert (witness and witness['price'])==t
            if witness:
                def hit(s):
                    v=(s-set(witness['erase']))|set(witness['add'])
                    return any(p<=v for p in paths)
                assert [hit(a),hit(b)]==[witness['wins']==i for i in (0,1)]
            pairs+=1
    return dict(families=total,distinct_pairs_tested=pairs,updates=steps)


def check_menus():
    states=masks(3)
    obj=list(antichains(states))
    labels=[next(abstract(3,f)) for f in obj]
    count=hits=0
    for k in range(3):
        for chosen in combinations(range(len(obj)),k):
            src=[obj[i] for i in chosen]
            key={s:tuple(labels[i][s] for i in chosen) for s in states}
            for j,tar in enumerate(obj):
                ok=all(key[a]!=key[b] or labels[j][a]==labels[j][b] for a,b in combinations(states,2))
                r=pivotal.compare(src,tar)
                assert r['recovers']==ok
                if not ok:
                    a,b=frozenset(r['left']),frozenset(r['right'])
                    assert key[a]==key[b] and labels[j][a]!=labels[j][b]
                else:
                    for h,recipe in r['unions']:
                        assert set(h)==set().union(*(set(c) for i,c in recipe))
                    for a in states:
                        def revealed(i,c):
                            extended=a|(set(r['universe'])-set(c))
                            return any(p<=extended for p in src[i])
                        out=all(any(revealed(i,c) for i,c in recipe) for h,recipe in r['unions'])
                        assert out==any(p<=a for p in tar)
                count+=1
                hits+=int(ok)
    return dict(queries=count,yes=hits)


class Pivotal(unittest.TestCase):
    def test_all_four(self):
        self.assertEqual(check_small()['families'],168)

    def test_all_menus(self):
        self.assertEqual(check_menus()['queries'],4220)

    def test_packets(self):
        a=pivotal.Memory([['x'],['a','b']])
        p=a.pack([],1)
        b=pivotal.Memory([['b','a'],['x'],['x','a']])
        self.assertEqual(p,b.pack([],1))
        self.assertEqual(a.step(p,['erase','x']),a.pack([],0))
        for f in [lambda:a.pack('x',1),lambda:a.size(True),lambda:a.state(['z']),
                  lambda:a.unrank(-1,1),lambda:a.unrank(a.size(1),1),
                  lambda:a.unpack(dict(p,bits='x')),lambda:a.step(p,'ab'),
                  lambda:a.step(a.pack([],0),['erase','a']),
                  lambda:pivotal.Memory([['b']]).unpack(p),
                  lambda:pivotal.solve([['x'],['a','b']],dict(packet=p,t=2)),
                  lambda:pivotal.solve([['x'],['a','b']],dict(packet=p,ops=[None])),
                  lambda:pivotal.solve([['b']],dict(packet=p,start=[])),
                  lambda:pivotal.Memory([[1],['x']]),lambda:pivotal.Memory([['']])]:
            with self.assertRaises(ValueError):
                f()

    def test_centered(self):
        for d,shape in enumerate([[1],[2],[4,2],[8,24,16]],1):
            rows=balance.solve(d)
            self.assertEqual([len(g) for q,g in rows['atoms']],shape)
            self.assertTrue(all(balance.valid(d,v) for q,g in rows['atoms'] for v in g))
            self.assertFalse(rows['residues'])
            paths=[v for q,v in rows['supports']]
            for other in paths:
                self.assertTrue(pivotal.compare([paths[0]],other)['recovers'])
        for d in [0,5,'3',True]:
            with self.assertRaises(ValueError):
                balance.solve(d)


if __name__=='__main__':
    unittest.main()
