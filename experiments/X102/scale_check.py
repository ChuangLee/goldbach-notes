#!/usr/bin/env python3
"""Exact finite checks for SCALE and COST. No third-party packages."""
import json,math
from fractions import Fraction as F
from functools import lru_cache

def pop(x):return bin(x).count('1')

def prime(n):
    # Deterministic Miller-Rabin in the 64-bit range.
    assert n<2**64
    if n<2:return False
    for p in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%p==0:return n==p
    d=n-1; s=0
    while d%2==0: d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:continue
        v=pow(a,d,n)
        if v in [1,n-1]: continue
        for _ in range(s-1):
            v=v*v%n
            if v==n-1:break
        else:return False
    return True

def subsets(B):
    i=B
    while i:
        yield i;i=(i-1)&B

def gadget(ps,allpairs=False):
    K=len(ps); full=(1<<K)-1; star=K%4==2 and not allpairs
    def G(B):
        k=pop(B)
        return int(k<=1 or (k==2 and not allpairs and not(star and B>>(K-1))))
    @lru_cache(None)
    def h(B):
        return G(B)-sum(h(a)*G(B^a) for a in subsets(B)
                        if a!=B and a&(B&-B))
    @lru_cache(None)
    def H(B):
        if not B:return 1
        return sum(h(a)*H(B^a) for a in subsets(B) if a&(B&-B))
    assert all(H(b)==G(b) for b in range(1<<K))
    pool=set(); labels={}
    for b in sorted(subsets(full),key=pop):
        P=math.prod(p for i,p in enumerate(ps) if 1<<i&b)
        labels[b]=[]
        for _ in range(abs(h(b))):
            while P in pool or not prime(P):P+=1
            labels[b].append(P);pool.add(P)
            if pop(b)==1:assert P==ps[b.bit_length()-1]
    def generate(B):
        if B==0:yield (),1
        for a in subsets(B):
            if not a&(B&-B) or not h(a):continue
            for q in labels[a]:
                for rest,sign in generate(B^a):
                    yield (q,)+rest,sign*(1 if h(a)>0 else -1)
    rows={}; tested={}
    for pp,sign in generate(full):
        n=math.prod(pp)
        assert n not in rows and len(set(pp))==len(pp)
        rows[n]=(sign,pp)
        ds=[1]
        for p in pp:ds +=[p*d for d in ds]
        for d in ds:tested[d]=tested.get(d,0)+sign
    lo,hi=min(rows),max(rows);w=hi-lo
    min_d=min(d for d,t in tested.items() if t)
    target=sum(s for _,(s,pp) in rows.items() if len(pp)==1)
    assert target==h(full)!=0 and tested[1]==0
    linear_domain=(w**K*5**(K-2) < (4*hi)**(K-2))
    if not allpairs and linear_domain:
        assert min_d**(K-1)<=hi**(K-2)
    return dict(recoverable_at_c_4_5=linear_domain,K=K,variant='full' if allpairs else 'cost',ps=ps,w=w,lo=lo,hi=hi,
                min_d=min_d,ok=w<min_d,delta_prime=target,num_rows=len(rows),tested_addresses=len(tested),
                actual_rows=[[n,s,list(pp)] for n,(s,pp) in sorted(rows.items())])

def check_decode(a,b,X=60000):
    theta=F(a,b); j=int(1/(1-theta)); K=j+1
    beta=1-F(2,K); xi=(theta-beta)/2
    s=lambda n:n**K<(X//2)**(K-2)
    q=lambda n:n**b<=X**a
    B=lambda n:int(n**b>=X**(b-a))
    small=lambda p:p**xi.denominator<=X**xi.numerator
    mob=[1]*(X+1); divisors=[[] for i in range(X+1)]; fac=[[] for i in range(X+1)]
    for i in range(1,X+1):
        if i>1 and not fac[i]:
            for t in range(i,X+1,i):mob[t]*=-1;fac[t].append(i)
            for t in range(i*i,X+1,i*i):mob[t]=0
        for t in range(i,X+1,i): divisors[t].append(i)
    @lru_cache(None)
    def conv(d,t):
        if t==0:return mob[d]
        return sum(conv(d//(u*v),t-1)*mob[v] for u in divisors[d] if B(u) for v in divisors[d//u])
    @lru_cache(None)
    def coeff(d):
        return sum(F(conv(d,t),t+1) for t in range(j+1))
    @lru_cache(None)
    def trunc(d):
        u=math.prod(p for p in fac[d] if small(p))
        return mob[u]*coeff(d//u)
    count=nop=0; mx=F(0);unit=0
    for n in range(X//2,X+1):
        if not mob[n]:continue
        count+=1; isP=int(len(fac[n])==1)
        short=[d for d in divisors[n] if s(d)]
        hit=[d for d in divisors[n] if not s(d) and q(d)]
        v=sum(trunc(d) for d in short)
        if not hit:
            nop+=1
            assert v==isP and all(coeff(d)==trunc(d) for d in short)
        else: mx=max(mx,abs(v)/len(hit))
        if j in (2,3):
            first=[d for d in divisors[n] if (s(d) if j==2 else d**3<X)]
            z=sum(mob[d] for d in first)
            assert abs(z-isP)<=len(hit)
            unit+=abs(z-isP)
    return dict(theta=str(theta),X=X,count=count,nop=nop,max_hit=str(mx),unit_fixes=unit)

if __name__=='__main__':
    examples=[[101,103,107],[101,103,107,109],[131,137,139,149,151,3457],[487,491,503,521,607,40639]]
    gd=[gadget(ps) for ps in examples]+[gadget([101,103,107,109],True)]
    assert all(d['ok'] for d in gd)
    assert [d['recoverable_at_c_4_5'] for d in gd]==[True,True,False,True,False]
    print(json.dumps(dict(gadgets=gd,decode=[check_decode(a,b) for a,b in [(1,2),(3,5),(2,3),(3,4),(4,5),(9,10)]]),indent=2))
