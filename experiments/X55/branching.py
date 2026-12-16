#!/usr/bin/env python3
"""对真实叶逐层保留全部非空桶，外加槽数不够时的最小反例。"""
from math import prod,factorial
from fractions import Fraction as F
from collections import Counter
import json
from adaptive import finite_control,merge_crt,sieve


def explore(X,D,r,rows,v,z=7):
    j0=(X-r+D-1)//D
    j1=(2*X-r+D-1)//D
    primes=[a for a in range(2,150) if v[a] and D%a]
    small=[a for a in primes if a<=z]
    left=tuple(range(len(rows)))

    def groups(ell,items):
        g={}
        for i in items:
            a,b,c,d=rows[i]
            u,w=(a,b) if a%ell else (c,d)
            assert u%ell
            h=(-w*pow(u,-1,ell))%ell
            g.setdefault(h,[]).append((i,u,w))
        return g

    y,m=0,1
    chosen=[]
    for ell in small:
        gr=groups(ell,left)
        h=max(gr,key=lambda x:len(gr[x])) if gr else 0
        y,m=merge_crt(y,m,h,ell)
        for i,u,w in gr.get(h,[]):
            chosen.append((u,w,ell))
        left=tuple(i for i in left if i not in {j for j,_,_ in gr.get(h,[])})
    new=[a for a in primes if a>z][:len(left)]
    full_m=m*prod(new)
    b=max([2*len(left),1]+new)
    levels=Counter()
    allocations=[]
    exact=set()
    losses=0

    def walk(j,M,items,labels,l):
        nonlocal losses
        levels[len(items)]+=1
        assert len(new)-l>=len(items)
        if not items:
            allocations.append((j,M))
            for k in range(j0+(j-j0)%M,j1,M):
                assert all((u*k+w)%p==0 for u,w,p in labels)
                if any(u*k+w==p for u,w,p in labels):
                    losses+=1
                else:
                    N=D*k+r
                    assert N not in exact and not finite_control(N,v)
                    exact.add(N)
            return F(1)
        ell=new[l]
        prob=F(0)
        for h,covered in groups(ell,items).items():
            u,z=merge_crt(j,M,h,ell)
            rest=tuple(i for i in items if i not in {j for j,_,_ in covered})
            prob+=walk(u,z,rest,labels+[(a,b,ell) for _,a,b in covered],l+1)/ell
        assert prob>=F(factorial(len(items)),b**len(items))
        return prob

    p=walk(y,m,left,chosen,0)
    assert sum(full_m//M for _,M in allocations)==p*prod(new)
    return dict(D=D,r=r,u=len(left),ell=new,tree_nodes=sum(levels.values()),paths=len(allocations),
                full_modulus=full_m,accepted_quotients=sum(full_m//M for _,M in allocations),
                ensemble_density=str(p/m),lower=str(F(factorial(len(left)),b**len(left)) / m),
                misses=len(exact),lost=losses,example=min(exact,default=None))


def run(n):
    X=1<<n
    v=sieve(2*X)
    # 控制器只读取模 6、5 或 7、4 或 8 的余数
    leaves=sorted({finite_control(N,v,True) for N in range(0,2520,2)})
    rows=[explore(X,D,r,L,v) for D,r,L in leaves]
    return dict(n=n,leaves=len(leaves),tree_nodes=sum(x['tree_nodes'] for x in rows),
            paths=sum(x['paths'] for x in rows),misses=sum(x['misses'] for x in rows),
            reached=sum(x['misses']>0 for x in rows),losses=sum(x['lost'] for x in rows),stats=rows)


if __name__=='__main__':
    # 若对 r 行只留 r−1 个素数，N−1，N−2 模 3 的两根不同，一步无法同时命中
    assert not any((j-1)%3==0 and (j-2)%3==0 for j in range(3))
    print(json.dumps(dict(status='数值',refs=['CRT-exact','Mertens','Selberg'],
        missing_slot=dict(rows=['j-1','j-2'],primes=[3],allowed=0),
        tests=[run(n) for n in (18,20,23)]),ensure_ascii=False,indent=2))
