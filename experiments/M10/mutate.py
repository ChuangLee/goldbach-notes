"""Grow sparse positions from the three-way collision. Replay only incoming events."""
from collections import Counter
from functools import lru_cache
from itertools import permutations
from math import isqrt
import json
import sys

import numpy as np

from learn import HERE, HIDDEN, records, words
from project import LABELS, allow
from stream import BANK
from triad import Triad


@lru_cache(None)
def color(n):
    # Invert the four M05 sprays at one destination. Use only positive x,y.
    val=0
    for k,(a,r) in enumerate(BANK):
        top=isqrt(n//(a+r*r))
        parity=0
        for start in range(1,top+1,65536):
            x=np.arange(start,min(top+1,start+65536),dtype=np.int64)
            y2=n-a*x*x
            y=np.sqrt(y2).astype(np.int64)
            parity ^= np.count_nonzero((y*y==y2)&(y>r*x))&1
        val |= parity<<k
    return val


def column(p,q,a,b,keys):
    n=p**a*q**b
    incoming={}
    for addr in keys:
        e,j,_,_=LABELS[addr]
        incoming[e,j]=[]
    # In each source exponent pair, enumerate the same k as M05.edges.
    # One successful pair of residual exponents gives one event.
    for u in range(a+1):
        for v in range(b+1):
            if (u,v) in ((0,0),(a,b)):
                continue
            src=p**u*q**v
            for (e,j),hits in incoming.items():
                t=1
                while u*t<=a and v*t<=b:
                    x,z=a-u*t,b-v*t
                    if (x==z==0) or (e and x%e==0 and z%e==0):
                        hits.append(src)
                    if not j:
                        break
                    t+=j
    for hits in incoming.values():
        hits.sort()
    out=0
    for i in keys:
        e,j,op,m=LABELS[i]
        bit=(color(n)&m).bit_count()&1
        for src in incoming[e,j]:
            b0=(color(src)&m).bit_count()&1
            bit=(op>>(2*bit+b0))&1
        out|=bit<<i
    return out


def votes(catalog,w):
    return sum(len({(w>>q&1)^flip for q,flip in rule})==1 for _,_,rule in catalog)


def judge_far(data,tri,catalog):
    mistakes=[]
    worst=(-1,0)
    histogram=Counter()
    for r,w in zip(data,words(data)):
        f=int(r[76:80].sum())
        if not f:
            continue
        y=w>>HIDDEN&1
        v=votes(catalog,w)
        errs=v if not y else len(catalog)-v
        worst=max(worst,(errs,min(int(n) for n in r[92:96] if n)))
        histogram[errs]+=f
        symbol=tri.read(lambda k:w>>k&1)
        if (symbol is not None)!=y:
            positions=[int(n) for n in r[92:96] if n]
            mistakes.append((positions,f,v,w))
    return mistakes,histogram,worst


def factor(n):
    counts=Counter()
    i=3
    while i*i<=n:
        while n%i==0:
            counts[i]+=1
            n//=i
        i+=2
    if n>1:
        counts[n]+=1
    return sorted(counts.items(),key=lambda item:item[1])


def main():
    tri=Triad()
    recipe=json.loads((HERE/'triad.json').read_text())
    catalog=recipe['catalog']
    cases,counts,worst=judge_far(records(sys.argv[1]),tri,catalog)
    ((where,f,v,w),)=cases
    (p0,a0),(q0,b0)=factor(where[0])
    keys=sorted(i for i in LABELS if i==HIDDEN or allow(i))
    keep=sum(1<<i for i in keys)
    assert column(p0,q0,a0,b0,keys)==w&keep
    bases=[3,5,7,11,13,17,19,23,29,31]
    pool=[]
    diff=Counter()
    for p,q in permutations(bases,2):
        for a in range(a0-2,a0+3):
            for b in range(b0-2,b0+3):
                n=p**a*q**b
                if not 2**28<n<2**40:
                    continue
                z=column(p,q,a,b,keys)
                bit=z>>HIDDEN&1
                label=tri.read(lambda i:z>>i&1)
                tally=votes(catalog,z)
                pool.append([p,q,a,b,label,tally,bit,hex(z)])
                diff[tally if not bit else len(catalog)-tally]+=1
    (HERE/'sprout.json').write_text(json.dumps(pool,separators=(',',':'))+'\n')
    report=dict(seed=[where,f,v],worst=worst,factors=[[p0,a0],[q0,b0]],
                natural_wrong_votes=dict(sorted(counts.items())),
                mutants=len(pool),on=sum(r[6] for r in pool),
                wrong_votes=dict(sorted(diff.items())),
                triad_errors=sum((r[4] is not None)!=r[6] for r in pool),
                majority_errors=sum((r[5]*2>len(catalog))!=r[6] for r in pool))
    (HERE/'stress.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)


if __name__=='__main__':
    main()
