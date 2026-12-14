"""Minimum full-order access given all proper projections. Integral primal and dual witnesses."""
from itertools import product
from math import prod
import json
from cube import (base_sets, tuples, observations, transform, TO_CELLS, TO_READS,
                  decode, verify, dot_index)


def cut(n,h,box,base,extra=None):
    k = len(box)
    U,V,B = base
    rows = list(tuples(U,k,h))
    T = observations(rows,V,B)
    z = transform(T,TO_CELLS)
    delta = -z[-1]
    assert delta>0
    # Positive on the alphabet without P. At a paired site values lie in {-1,0,1}.
    forms = {'D':(0,1,-1),'L':(1,-1,0),'R':(0,0,1),'LD':(1,0,-1)}
    c = [prod(forms[f][i] for f,i in zip(box,indices)) for indices in product(range(3),repeat=k)]
    support = [''.join(w) for w in product('VB',repeat=k) if c[dot_index(w,'UVB')]]
    value = sum(u*v for u,v in zip(c,T))
    assert value < 0
    assert sum(z[dot_index(a,'LRD')] for a in product(*box)) == value
    changes = []
    used = set()

    def repair(change):
        assert not used.intersection(change)
        alt = T.copy()
        for name,val in change.items():
            assert set(name) <= set('VB') and len(name)==k and val
            alt[dot_index(name,'UVB')] += val
        cells = transform(alt,TO_CELLS)
        if min(cells)<0:
            return False
        assert transform(cells,TO_READS)==alt
        assert verify(rows,list(decode(cells,k)),alt)==0
        used.update(change)
        changes.append(change)
        return True

    for word in product('VB',repeat=k):
        repair({''.join(word):delta*(-1)**word.count('B')})
    for change in extra or []:
        assert repair(change)
    # Every collection ruling out a repair must read a changed coordinate in its support.
    assert len(changes)==len(support)
    assert all(len(set(r).intersection(support))==1 for r in changes)
    hits = sum(x in B and x not in V for row in rows for x in row)
    assert hits >= -value
    return dict(N=n,h=h,rows=len(rows),box=box,score=value,actual=hits,raw=T,
                signed=z,required=len(support),full=support,repairs=changes)


if __name__ == '__main__':
    n = 67108892
    base = base_sets(n)
    out = [cut(n,2310,['D','D','LD','D'],base),
           cut(n,8820,['L','R','D','D'],base,[{'VBBV':12,'BVVV':-1},{'VBBB':-12,'BBVB':-1}])]
    print(json.dumps(out,separators=(',',':')))
