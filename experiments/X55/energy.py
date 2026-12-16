#!/usr/bin/env python3
"""真实补数表上整除列的平方范数与对偶。见 ENTROPY.md §8、§9。"""
from math import log,exp,prod
from collections import Counter
from entropy import least_factors,factor
import json


def divisors(m,g,D):
    a=[1]
    while m>1:
        p=g[m] or m
        part=[]
        r=1
        while m%p==0:
            m//=p
            r*=p
            part.extend(u*r for u in a if u*r<=D)
        a+=part
    return a


def experiment(n,K):
    X=(1<<n)-1
    lo=X//2+1
    D=int(X/exp(log(X)**.4))
    g=least_factors(X)
    flags={}
    def high(x):
        f=factor(x,g)
        if f not in flags:
            widths=[w for w,_ in f]
            flags[f]=n**sum(widths)>=K**n*prod(w**w for w in widths)
        return flags[f]
    cases=[]
    for num in [150,157,165]:
        N=(num*X+100)//200*2
        left=max(lo,N-X)
        top=min(X,N-lo)
        pairs=[]
        for rotate in (0,1):
            A=[]
            candidates=gold=0
            for x in range(left,top+1):
                p=N-x
                v=p if not rotate else (p+210 if p+210<=top else left+(p-left)%210)
                assert left<=v<=top and (v-p)%210==0
                if g[v]:continue
                candidates+=1
                gold+=not g[x]
                if high(x):A.append(x)
            cols=Counter()
            for m in A:cols.update(divisors(m,g,D))
            norm=sum(d*u*u for d,u in cols.items())
            assert cols[1]==len(A)
            assert sum(sum(d*cols[d] for d in divisors(m,g,D)) for m in A)==norm
            pairs.append(dict(rotate=rotate,prime_rows=candidates,gold=gold,
                high_entropy=len(A),distinct_columns=len(cols),occurrences=sum(cols.values()),
                repeats_removed_norm=sum(d*u for d,u in cols.items()),energy=norm,
                omitted_to_true=len(A)/gold if gold else None))
        assert pairs[0]['prime_rows']==pairs[1]['prime_rows']
        cases.append(dict(N=N,results=pairs))
    return dict(n=n,X=X,D=D,K=K,cases=cases)


if __name__=='__main__':
    print(json.dumps(dict(status='数值',refs=['Tao-small-arc','Selberg','Mertens'],
        tests=[experiment(n,K) for n,K in ((13,2),(16,3),(19,4),(21,5))]),
        ensure_ascii=False,indent=2))
