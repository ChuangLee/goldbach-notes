#!/usr/bin/env python3
"""Independent integer and finite-grid checks for REAL.md and REVERSE.md."""
import json
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from collections import Counter
from math import log, factorial, prod, exp

def local():
    z = [F(1, k) for k in range(2, 8)]
    rho = F(3,10)
    m = (1-z[0])*(1-z[1])*(1-rho+rho*(1-z[2])*(1-z[3]))
    v = (1-z[4])*(1-z[5])
    checks = 0
    for ell in [2,3,5,7,11]:
        for N,t,j in [(1,1,0),(ell,1,1),(1,ell**2,2)]:
            lhs = F(0)
            for a in range(ell):
                for color in [0,1]:
                    lhs += (rho if color else 1-rho)*prod(1-z[i] for i in range(6) if
                          (a == 0 and (i<2 or (i<4 and color))) or
                          (i>=4 and (N-t*a)%ell==0))
            assert lhs/ell == 1+[m+v-2,m*v-1,m-1][j]/ell
            checks += 1
    for x,y,a,b in [(2,3,5,7),(1,1,1,1),(9,3,1,15)]:
        p = lambda s:F(s*(s+a+b),(s+a)*(s+b))
        actual=prod(F(sum(subset))**((-1)**(k+1)) for k in range(1,5)
                    for subset in combinations((x,y,a,b),k))
        assert actual == F(a*b,a+b)*p(x)*p(y)/p(x+y)
    return dict(local=checks, mellin=3)

def sieve(N):
    spf=list(range(N+1))
    for p in range(2,int(N**.5)+1):
        if spf[p]==p:
            for m in range(p*p,N+1,p):
                if spf[m]==m: spf[m]=p
    mu,la,rad=[1]*(N+1),[1]*(N+1),[1]*(N+1)
    for x in range(2,N+1):
        p=spf[x]; m=x//p; la[x]=-la[m]
        mu[x]=-mu[m] if m%p else 0
        rad[x]=rad[m]*(p if m%p else 1)
    return spf,mu,la,rad

def chi(x):
    if x<=1: return 0.
    if x>=2: return 1.
    return 1/(1+exp(min(60,1/(x-1)-1/(2-x))))

def arithmetic(N,h):
    spf,mu,la,rad=sieve(N)
    L=log(N); D=1/3
    A=lambda x:max(x-D,0) if not h else (x-D)*chi((x-D)/h)
    B=lambda x:min(x-D,0) if not h else (x-D)*chi((D-x)/h)
    g=lambda x:x-D-A(x)-B(x)
    out=Counter(); first=None; worst=0; nr=0
    for p in range(2,N//2+1):
        if spf[p]!=p: continue
        n=N-p; nr+=1; sf=[]; m=rad[n]
        while m>1: sf.append(spf[m]); m//=spf[m]
        ds=[1]
        for q in sf: ds += [q*d for d in ds]
        delta=log(n//rad[n])/L
        W=lambda b:sum(mu[d]*b(log(d)/L) for d in ds)
        C=lambda b:sum(mu[d]*b(log(n//d)/L) for d in ds)
        J=lambda b:mu[rad[n]]*W(lambda x:b(x+delta))
        Uraw=C(A); U=mu[n]**2*Uraw; V=mu[n]*W(B); Vlam=la[n]*W(B); G=mu[n]*W(g)
        P=log(n)/L if spf[n]==n else 0
        eps=max(abs(U+V+G-P),abs(Uraw-J(A)),abs(C(B)-J(B)),abs(C(g)-J(g)))
        assert eps<1e-12, (N,h,p,n,eps)
        worst=max(worst,eps)
        if first is None and abs(Uraw+Vlam+G-P)>1e-7:
            first=dict(p=p,n=n,rad=rad[n],defect=round(Uraw+Vlam+G-P,12))
        for key,val in dict(Uraw=Uraw,U=U,V=V,Vlam=Vlam,G=G,P=P,absB=abs(W(B)),absGap=abs(W(g))).items():
            out[key]+=2*L*log(p)/N*val
    return dict(N=N,h=h,rows=nr,worst_abs_err=worst,first_unprojected_failure=first,
                scale="2 log N / N (no singular series)",totals={k:round(v,11) for k,v in out.items()})

@lru_cache(None)
def parts(n,m=999):
    if not n: return [()]
    return [(k,)+t for k in range(min(m,n),0,-1) for t in parts(n-k,k)]

def add(v,w):
    return tuple(sorted(v+w,reverse=True))

def row(n,s,v,sgn):
    return {add(v,w): (-1 if sgn and (len(w)+len(v))%2 else 1)*
                    (factorial(n-s)//prod(k**t*factorial(t) for k,t in Counter(w).items()))
            for w in parts(n-s)}

def rank(rows,prime=1000003):
    basis={}
    for vec in rows:
        vec={k:v%prime for k,v in vec.items() if v%prime}
        while vec:
            k=max(vec)
            if k not in basis:
                inv=pow(vec[k],-1,prime)
                basis[k]={a:b*inv%prime for a,b in vec.items()}; break
            f=vec[k]
            for a,b in basis[k].items():
                vec[a]=(vec.get(a,0)-f*b)%prime
                if not vec[a]: del vec[a]
    return len(basis)

def grid(n):
    r=(n+2)//3; out=[]
    for l in range(r):
        mat=[row(n,s,v,sgn) for sgn,top in [(False,n-r),(True,l)]
             for s in range(top+1) for v in parts(s)]
        rk=rank(mat)
        dim=sum(t[0]<r and len(t)<n-l for t in parts(n))
        assert rk+dim==len(parts(n))
        loose=rank(mat+[{(n,):1}])>rk
        assert loose==(l<=r-3)
        if loose:
            m=l+1
            weight=lambda t:(-1)**(len(t)+1)*(1-m*t.count(m))
            assert weight((n,))==1
            assert all(sum(weight(t)*w for t,w in eq.items())==0 for eq in mat)
        out.append([l,dim,int(loose)])
    return dict(n=n,r=r,l_dim_free=out)

def finite(K):
    for j in range(3,35):
        h=F(1,2**j); a=F(1,3)-3*h/2; X=F(694*j,1000)
        B=h**2/(a*(1-a))*sum(2**k*sum(X**t/factorial(t) for t in range(k+1)) for k in range(K-1))
        if B<1: return dict(K=K,h=str(h),upper=str(F((B*10**10).__ceil__(),10**10)),decimal=round(float(B),10))

def sharpen(K,n,millis):
    h=F(1,n); a=F(1,3)-3*h/2; c=F(1,3)+h/2; X=F(millis,1000)
    assert sum((2*X)**j/factorial(j) for j in range(41)) > 4*c*(1-c)/h**2
    B=h**2/2*(1/(a*(1-a))+1/(c*(1-c)))*sum(2**k*sum(X**t/factorial(t) for t in range(k+1)) for k in range(K-1))
    assert B<1
    return dict(K=K,n=n,X=str(X),upper_units_1e10=(B*10**10).__ceil__())

if __name__=='__main__':
    print(json.dumps(dict(local=local(),
            integer=[arithmetic(N,h) for N in [65536,60060,99982,201202] for h in [0,1/32]],
            sharpen=[sharpen(*v) for v in [(6,62,4075),(7,134,4842),(8,288,5606)]], grid=[grid(n) for n in range(3,15)], finite=[finite(K) for K in range(3,14)]),
            ensure_ascii=False,indent=2))
