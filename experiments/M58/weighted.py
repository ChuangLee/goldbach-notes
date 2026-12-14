"""Classify all Z/4 weights on five active vertices that could miss a residue.
No assumption that degrees within the five equal degrees in the ambient graph.
"""
from collections import Counter
from itertools import product, combinations
import json
from hashlib import sha256
from mod4 import pairs, extend


def form(n,q):
    sign = dict(zip(pairs(n),q))
    core = sorted({v for e,w in sign.items() if w%2 for v in e})
    if not core:
        return None
    for (a,b),w in sign.items():
        count = (a in core)+(b in core)
        if count==2:
            if w%2==0:
                return None
        elif w!=2*count:
            return None
    triangles = {sign[i,j]*sign[j,k]*sign[i,k]%4 for i,j,k in combinations(core,3)}
    if len(triangles)>1:
        return None
    eta = next(iter(triangles),1)
    eps = {v:eta*sign[core[0],v]%4 for v in core[1:]}
    eps[core[0]] = 1
    assert all(sign[i,j]==eta*eps[i]*eps[j]%4 for i,j in combinations(core,2))
    return core,eta,eps


def local():
    # A missing 3 is a missing 1 after negating every weight. 0 occurs at a constant.
    out = []
    for missing in (1,2):
        old = {((),())}
        sizes = []
        for n in range(1,6):
            old = extend(old,n,missing,range(4))
            sizes.append(len(old))
        live = sorted((p,q) for p,q in old if any(v%2 for v in q)
                      and len({i for e,w in zip(pairs(5),q) if w for i in e})==5)
        types = Counter()
        for p,q in live:
            result = form(5,q)
            assert result is not None
            types[len(result[0])] += 1
        assert len(live)=={1:56,2:116}[missing]
        out.append(dict(missing=missing,levels=sizes,active=len(live),
                        core_sizes=dict(sorted(types.items())),
                        sha256=sha256(json.dumps(live,separators=(',',':')).encode()).hexdigest()))
    return out


def fixed_support():
    # Independent check on disconnected matchings and the sparse equality case.
    for a,b,c in product(range(1,4),repeat=3):
        if (a,b,c)!=(2,2,2):
            assert {(a*i+b*j+c*k)%4 for i,j,k in product(range(2),repeat=3)}==set(range(4))
    # With a fixed odd edge and h leaves, each leaf contributes one parity bit to the sum.
    for x,y,z in product(range(4),repeat=3):
        pair = int(x and y and x!=y)
        cross = int(x and z and x!=z)+int(y and z and y!=z)
        if (pair+2*cross)%4==2:
            assert (x==0)+(y==0)==1
    return True


if __name__=='__main__':
    print(json.dumps(dict(local=local(),matching_and_pair=fixed_support()),separators=(',',':')))
