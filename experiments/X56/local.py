#!/usr/bin/env python3
"""核验 X56 §3 和 §5。所有投影及所检验的加法特征和均用整数或 Fraction。"""
from math import gcd,prod
from fractions import Fraction as F
from collections import Counter
import json


def mobius(n):
    eps=1
    p=2
    while p*p<=n:
        if n%p==0:
            n//=p
            eps=-eps
            if n%p==0:return 0
        p+=1
    return eps if n==1 else -eps


def ram(q,N):
    return sum(d*mobius(q//d) for d in range(1,q+1) if q%d==0 and N%d==0)


def char(q,n):
    if gcd(n,q)>1:return 0
    out=1
    a=q
    while a%2==0:a//=2
    f=q//a
    if f==4:out=(-1)**(((n%4)-1)//2)
    if f==8:out=(-1)**(((n%8)**2-1)//8)
    for p in (3,5,7,11,13):
        if a%p==0:
            a//=p
            out*=1 if pow(n,(p-1)//2,p)==1 else -1
    assert a==1 and f in (1,4,8)
    return out


def units(q):return [x for x in range(q) if gcd(x,q)==1]


def test(q):
    U=units(q)
    sums=Counter()
    bad_uniform=bad_omit=None
    for N in range(0,2*q,2):
        if N>=q and q%2==0:continue
        dual=[u for u in U if gcd(N-u,q)==1]
        T=len(dual)
        C=sum(char(q,u) for u in dual)
        J=sum(char(q,u)*char(q,N-u) for u in U)
        assert C==mobius(q)*char(q,N)
        assert J==char(q,-1)*ram(q,N)
        if T==abs(C):continue
        r={s:F(C+s*J,T+s*C) for s in (1,-1)}
        scale=1+max(map(abs,r.values()))
        weights=[((1-r[char(q,N-x)]*char(q,x)) if x in dual else 1)/scale for x in range(q)]
        assert all(0<=w<=1 for w in weights)
        one_group=[1-char(q,x)*F(C,T) for x in range(q)]
        sums['N']+=1
        for a in range(q):
            coeff=[(char(q,u),a*u%q) for u in U if gcd(N-a*u,q)==1]
            for j in (0,1):
                table=[(c*char(q,N-z)**j,z) for c,z in coeff]
                assert sum(k*weights[z] for k,z in table)==0
                sums['local_projection']+=1
                if gcd(a,q)>1:sums['nonunit_d']+=1
                orig=sum(k for k,z in table)
                flat=sum(k*one_group[z] for k,z in table)
                if gcd(N,q)**2<=q and j==1 and flat and bad_uniform is None:
                    bad_uniform=dict(N=N,a=a,correlation=str(flat))
                if gcd(N,q)**2<=q and orig and bad_omit is None:
                    bad_omit=dict(N=N,a=a,exponent=j,correlation=orig)
        for t in (1,2,3,4,5,6,9,11):
            if gcd(t,q)>1:continue
            for z in (0,1,2,7,24):
                for j in (0,1):
                    # 先合并 a 的全体 q 方向。t 方向保留 Ramanujan 和。
                    lhs=sum(q*char(q,b)**j*ram(t,b+z-N) for b in units(q*t) if (b+z-N)%q==0)
                    rhs=q*int(gcd(N-z,q)==1)*char(q,N-z)**j*mobius(t)*ram(t,z-N)
                    assert lhs==rhs
                    sums['full_group']+=1
    return dict(q=q,tests=dict(sums),without_projection=bad_omit,one_projection_only=bad_uniform)


if __name__=='__main__':
    data=[test(q) for q in (3,4,5,7,8,12,15,20,24,35,40,60,65)]
    all_tests=sum((Counter(a['tests']) for a in data),Counter())
    print(json.dumps(dict(status='数值',scope='仅核有限局部恒等式，未假定这些特征存在实例外零点',
        summary=dict(all_tests),cases=data),ensure_ascii=False,indent=2))
