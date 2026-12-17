"""Freeze every composite in every row and every low label. Reassign prime holes only."""
from collections import Counter
from fractions import Fraction
import json
from joint import HERE,case,digest
from integer import sieve


def probe(lp,n,a,b):
    raw=case(lp,n,3,a,b,raw=True,spread=True)
    grid=raw["bounds"]
    out=dict(N=n,true_pairs=raw["pp"],counts_equal=raw["same_report"],complete=raw["complete"])
    if not raw["complete"]:
        out["failure"]=raw["erase"]["losses"]+raw["add"]["losses"]
        return out
    start,stop=grid[1],grid[-1]
    ps={p for p in range(2,stop) if lp[p]==p}
    high=sorted(p for p in ps if p>=start)
    holes={p for p in high if n-p in ps}
    cells=[list(filter(lambda x:lo<=x<hi,high)) for lo,hi in zip(grid[1:],grid[2:])]
    block={p:i for i,group in enumerate(cells) for p in group}
    assert len(holes)==raw["pp"]
    t1=list(map(set,raw['erase']['tables']))
    c=[t-ps for t in t1]
    t2=[(set(t)&ps)|f for t,f in zip(raw['add']['tables'],c)]
    # Cyclic shift by one prime within each unchanged cell.
    turn={p:group[(i+1)%len(group)] for group in cells for i,p in enumerate(group)}
    t3=[{turn.get(x,x) for x in t} for t in t1]
    assert all(max(x//lp[x] for x in f)<start for f in c)
    assert all(n-x not in ps and n-x not in c[0] for x in c[0])
    def inspect(tables):
        assert all(t-ps==f for t,f in zip(tables,c))
        assert all({x for x in t if x<start}=={x for x in u if x<start} for t,u in zip(tables,t1))
        mask={x:sum((x in t)<<k for k,t in enumerate(tables)) for x in set.union(*tables)}
        assert all(mask[p] in (3,5,6) for p in ps)
        assert all(mask[lp[x]]!=7 and mask[x//lp[x]]!=7 for f in c for x in f)
        multisets=[Counter(mask.get(x,0) for x in range(lo,hi)) for lo,hi in zip(grid,grid[1:])]
        mass={x:v.bit_count() for x,v in mask.items()}
        m=[[sum(n-p in y for p in x) for y in tables] for x in tables]
        assert sum(map(sum,m))==sum(w*mass.get(n-x,0) for x,w in mass.items())
        return m,mass,multisets
    m0,q0,h0=inspect(t1)
    m1,q1,h1=inspect(t2)
    ms,qs,hs=inspect(t3)
    assert q0==q1==qs and h0==h1==hs
    assert m0[0][0]==0 and m1[0][0]==len(holes)
    expected=0
    A=[sum(p in t1[0] for p in g) for g in cells]
    B=list(map(len,cells))
    for p in holes:
        i,j=block[p],block[n-p]
        pr=Fraction(A[i],B[i])
        if p!=n-p:
            pr*=Fraction(A[j]-int(i==j),B[j]-int(i==j))
        expected+=pr
    out.update(erase=m0,keep=m1,rotate=ms,summed=sum(map(sum,m0)),expected=str(expected),
               expected_rounded=round(float(expected),4),locked=[digest(f) for f in c],
               common_counts=digest([8*x+v for x,v in q0.items()]),
               changed=sum(x not in t2[0] for x in t1[0]))
    return out


def experiment():
    plan=json.loads((HERE/"fixed-plan.json").read_text())
    ns=plan["seen"]+plan["fresh"]
    lp=sieve(max(ns))
    return [probe(lp,n,*plan["tau"]) for n in ns]


if __name__=="__main__":
    print(json.dumps(experiment(),separators=(",",":")))
