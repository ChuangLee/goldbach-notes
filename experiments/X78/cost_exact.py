#!/usr/bin/env python3
"""从浮点搜索读分拆名称，在有理数上独立求解两边，逐格验证。"""
import json
from fractions import Fraction as F
from pathlib import Path
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent/"X75"))
from shape_test import partitions
from math import gcd
from functools import reduce


def row(w):
    m=sum(w)//2
    a=[1]+[0]*(m-1)
    for s in w:
        for u in range(m-1,s-1,-1):
            a[u]-=a[u-s]
    return a


def solve(A,b):
    n=len(b)
    assert len(A)==n and all(len(r)==n for r in A)
    W=[list(map(F,r))+[F(c)] for r,c in zip(A,b)]
    for j in range(n):
        i=next(i for i in range(j,n) if W[i][j])
        W[i],W[j]=W[j],W[i]
        v=W[j][j]
        W[j]=[a/v for a in W[j]]
        for i in range(n):
            if i==j or W[i][j]==0:
                continue
            v=W[i][j]
            W[i]=[x-v*y for x,y in zip(W[i],W[j])]
    return [r[-1] for r in W]


def certify(n,support):
    k=n//2-1
    assert len(support)==k
    assert all(sum(w)==n and len(w)>=2 and min(w)>0 for w in support)
    A=[row(w)[1:] for w in support]
    x=solve(A,[-1]*k)
    d=solve(list(zip(*A)),[-1]+[0]*(k-1))
    assert min(d)>=0 and sum(d)==x[0]
    check=[sum(c*r[i] for c,r in zip(d,A)) for i in range(k)]
    assert check==[-1]+[0]*(k-1)
    h=[F(1)]+x
    dnm=reduce(lambda a,b:a//gcd(a,b)*b,(v.denominator for v in h))
    H=[int(v*dnm) for v in h]
    count=ties=0
    for l in range(2,n+1):
        for w in partitions(n,l):
            score=sum(c*b for c,b in zip(H,row(w)))
            assert score>=0,(n,w,score)
            count+=1
            ties+=int(score==0)
    raw=n*(1-h[1])
    return dict(n=n,partitions=count,ties=ties,h_num=H,h_den=dnm,
                dual=[[w,str(c)] for w,c in zip(support,d)],min_cost=str(raw),
                value=float(raw),tensor_lb=str(raw*(raw-2)))


if __name__=='__main__':
    candidates=json.loads(Path('cost_search.json').read_text())
    out=[]
    for grid in candidates:
        if grid is None or grid['n']%2:
            continue
        n=grid['n']
        support=[w for w,c in grid['support']]
        if n==40 and len(support)==18:
            support.append([1]*n)
        a=certify(n,support)
        out.append(a)
        print(n,a['partitions'],a['ties'],a['value'],flush=True)
    Path('cost_exact.json').write_text(json.dumps(out,indent=2)+'\n')
