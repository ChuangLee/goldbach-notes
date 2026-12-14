"""Compile priorities using only the public strong-screen layout."""
from collections import Counter,defaultdict
from functools import reduce
from math import gcd
from operator import and_

from envelope import load,emit,read,ORDERS,accepted
from period import members,move,images
import options

A,B='23156','51236'


def maxima():
    import numpy as np
    # For any allowed lower address x=96t+r, (x,2310)=1. Ignore every
    # upper deletion, stronger screen and endpoint cut. Include every image.
    supports=set()
    for t in range(385):
        columns=Counter((r>>1)&15 for r in range(1,96,2) if gcd(96*t+r,2310)==1)
        assert max(columns.values())<=2
        u=sum(1<<k for k in columns)
        d=sum(1<<k for k,v in columns.items() if v==2)
        supports.update((v<<16)|move(d,p) for v,p in images(u))
    array=np.array(sorted(supports),dtype=np.uint32)
    # A bitset of all supersets for each of 32 elementary requirements.
    bank=[int.from_bytes(np.packbits((array>>j)&1,bitorder='little').tobytes(),'little') for j in range(32)]
    return len(array),bank


def compatible(bank,u,d):
    v=(u<<16)|d
    return bool(reduce(and_,(bank[j] for j in members(v))))


def observation(d):
    return [(d>>j)&1 for j in range(16)]


def choice(u,d,rules):
    # Inputs are canonical, with the active mask ordered before the duplicate mask.
    if str(u) in rules:
        mask,values=rules[str(u)]
        return B if (d&mask) in values else A
    return B if u.bit_count()>=14 else A


def run():
    cases,rows=load()
    size,bank=maxima()
    joint=(1<<120)-1
    targets=defaultdict(list)
    tests=[]
    grouped=Counter()
    for (u,d,n),row in zip(cases,rows):
        if not compatible(bank,u,d):
            continue
        k=reduce(and_,row)
        avail=[s for s in (A,B) if k>>ORDERS.index(s)&1]
        assert avail
        grouped[''.join(avail)]+=n
        joint&=k
        tests.append((u,d,n,k))
        if len(avail)==1:
            targets[u].append([str(d),observation(d),avail])
    assert not joint
    rules={}
    inputs={}
    minimal={}
    for u,forced in sorted(targets.items()):
        if len({r[2][0] for r in forced})==1:
            assert choice(u,0,{})==forced[0][2][0]
            continue
        data=dict(keys=['d'+str(i) for i in range(16)],rows=forced)
        z=options.solve(data)
        first=z['rules'][0]
        mask=sum(1<<int(x[1:]) for x in first['read'])
        on=sorted({int(k)&mask for k,y,v in forced if B in v})
        rules[str(u)]=[mask,on]
        inputs[str(u)]=data
        minimal[str(u)]=dict(width=len(first['read']),count=len(z['rules']),first=first)
    for u,d,n,k in tests:
        assert k>>ORDERS.index(choice(u,d,rules))&1
    print('images',size,'cases',len(tests),grouped)
    print('exceptions',rules)
    print('minimal',[(u,m['width'],m['count']) for u,m in minimal.items()])
    emit('dispatch',dict(low=A,high=B,rules=rules,inputs=inputs,keys=minimal,
                         images=size,cases=len(tests),hits=grouped,layouts=sum(grouped.values())))
    return rules


if __name__=='__main__':
    run()
