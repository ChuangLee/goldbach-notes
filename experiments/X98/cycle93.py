#!/usr/bin/env python3
"""Exact continuous cap on signed cycle mixtures. Standard library only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb,factorial,prod,lcm
import json

examples=[
    (F(3,8),[0,0,0,162954,-1114739,3580037,-4892106,2389365]),
    (F(1,3),[0,0,0,0,1397971,-5740085,11930747,-12168797,4826981])
]
def solve(rows):
    n=len(rows)
    a=[list(map(F,r)) for r in rows]
    for i in range(n):
        k=next((j for j in range(i,n) if a[j][i]),None)
        if k is None:return
        a[i],a[k]=a[k],a[i]
        u=a[i][i]
        a[i]=[q/u for q in a[i]]
        for j in range(n):
            if i!=j and a[j][i]:
                c=a[j][i]
                a[j]=[q-c*t for q,t in zip(a[j],a[i])]
    return tuple(r[-1] for r in a)
def determinant(rows):
    a=[list(v) for v in rows]
    d=F(1)
    for j in range(len(a)):
        p=next((h for h in range(j,len(a)) if a[h][j]),None)
        if p is None:return F(0)
        if p!=j:
            a[p],a[j]=a[j],a[p]
            d=-d
        d*=a[j][j]
        for h in range(j+1,len(a)):
            if a[h][j]:
                c=a[h][j]/a[j][j]
                a[h]=[x-c*y for x,y in zip(a[h],a[j])]
    return d

def chart(k,D,m):
    # z_i=i(t_i-t_{i+1}); t_j=sum_{i>=j} z_i/i, 1-based.
    extra={0:[(1,-1,D)],1:[(1,1,D),(1,-1,2*D),(2,-1,D)],
           2:[(1,1,2*D)],3:[(2,1,D)]}[m]
    verts=set()
    for n in range(1,min(3,k)+1):
        for I in combinations(range(1,k+1),n):
            for J in combinations(extra,n-1):
                u=solve([[1]*n+[1]]+[[F(int(i>=j),i) for i in I]+[b] for j,s,b in J])
                if not u or min(u)<=0:continue
                t=tuple(sum((h/i for i,h in zip(I,u) if i>=j),F(0)) for j in range(1,k+1))
                if all(s*(t[j-1]-b)>=0 for j,s,b in extra):verts.add(t)
    P=sorted(verts)
    facets=[]
    for j in range(k):
        facets.append(frozenset(i for i,t in enumerate(P) if t[j]==(t[j+1] if j+1<k else 0)))
    facets.extend(frozenset(i for i,t in enumerate(P) if t[j-1]==b) for j,s,b in extra)
    def triang(S,d):
        if len(S)<d+1:return
        if len(S)==d+1:
            yield tuple(sorted(S))
            return
        p=max(sorted(S),key=lambda i:sum(i in s for s in facets))
        faces=sorted(set(S&f for f in facets if p not in f and len(S&f)>=d),
                     key=lambda f:tuple(sorted(f)))
        for f in faces:
            for s in triang(f,d-1):yield (p,)+s
    seen=set()
    for s in triang(frozenset(range(len(P))),k-1):
        rows=tuple(sorted(P[i] for i in s))
        if rows in seen:continue
        seen.add(rows)
        if determinant(rows):yield rows

def signed_peak(D,A,eta=F(0)):
    return sum(a*sum((-1)**j*comb(n,j)*max(0,1-n*eta-j*(D-eta))**(n-1)
                     for j in range(n+1)) for n,a in enumerate(A) if a)

def add(dest,p,factor):
    if factor:
        for i,z in p.items():dest[i]+=factor*z
def mul(p,linear):
    out=defaultdict(int)
    for j,v in enumerate(linear):
        if v:
            shift=1<<(4*j)
            for t,z in p.items():out[t+shift]+=v*z
    return out

def bezier(V,D,m,A):
    k=len(V);N=len(A)-1
    assert 2<=k<=N<16 and F(1,3)<=D<F(1,2)
    M=[0]*k
    if m==1:M[0]=1
    if m==2:M[0]=2
    if m==3:M[:2]=[1,1]
    B=lcm(D.denominator,*(q.denominator for v in V for q in v))
    Fm=[tuple(int(B*v[i]) for v in V) for i in range(k)]
    q=int(B*D);one=(B,)*k
    # strip prod t_i, aggregate degree n-i after processing i parts
    T={0:{0:1}}
    for i,X in enumerate(Fm):
        R=defaultdict(lambda:defaultdict(int))
        for b,P in T.items():
            for r in range(M[i]+1):
                W=P
                L=tuple(v-r*q for v in X)
                for h in range(1,N-k+i+2-b):
                    if h>1:W=mul(W,L)
                    add(R[b+h],W,(-1)**r*comb(h,r)*comb(b+h,h))
        T=R
    p=defaultdict(int)
    for j,Y in T.items():
        if not A[j]:continue
        for _ in range(N-j):Y=mul(Y,one)
        add(p,Y,A[j])
    for X in Fm:p=mul(p,X)
    # Check H and -H against the same homogeneous denominator.
    zscale=B**N*factorial(N)
    fac=[factorial(j) for j in range(N+1)]
    top=max((abs(v)*prod(fac[(t>>(4*j))&15] for j in range(k)) for t,v in p.items()),default=0)
    assert min(p.values(),default=0)>=0
    return F(top,zscale),len(p)

def split(V):
    k=len(V)
    i,j=max(combinations(range(k),2),key=lambda ij:sum((x-y)**2 for x,y in zip(V[ij[0]],V[ij[1]])))
    t=tuple((q+w)/2 for q,w in zip(V[i],V[j]))
    for h in (i,j):yield V[:h]+(t,)+V[h+1:]

def ceil_e9(x):
    return -(-x*10**9//1)

def check(D,A,eta=F(1,10**8)):
    assert __debug__
    assert not any(A[:3]) and all(not a or n*D>1 for n,a in enumerate(A))
    N=len(A)-1
    peak=signed_peak(D,A)
    error=eta*sum(abs(a)*n*(2*n-1) for n,a in enumerate(A))
    peak_eta=signed_peak(D,A,eta)
    assert abs(peak-peak_eta)<=error<peak
    uniform=(F(999,1000)*peak+error)/(peak-error)
    assert uniform<F(9996,10000)
    out=[]
    for k in range(2,N+1):
        cells=0;calls=0;depth=0;top=F(0);terms=0
        volume=F(0)
        def walk(V,m,l):
            nonlocal calls,depth,top,terms
            calls+=1
            z,p=bezier(V,D,m,A)
            if z*1000<=999*peak:
                top=max(top,z);depth=max(depth,l);terms+=p
                return
            if l>=48:
                print("failed",float(z/peak),m,V);raise ValueError
            for U in split(V):walk(U,m,l+1)
        for m in range(4):
            for V in chart(k,D,m):
                volume+=abs(determinant(V))
                cells+=1;walk(V,m,0)
        assert volume==F(1,factorial(k))
        out.append(dict(k=k,initial=cells,calls=calls,depth=depth,terms=terms,
                        normalized_volume=str(volume),uncut_ratio_ceil_e9=ceil_e9(top/peak),
                        cut_ratio_ceil_e9=ceil_e9((top+error)/peak_eta)))
    return dict(D=str(D),orders=N,coeff=A,peak=str(peak),eta=str(eta),error=str(error),
                peak_eta=str(peak_eta),sign_error_ceil_e9=ceil_e9(error/peak_eta),safe_uniform_ceil_e9=ceil_e9(uniform),bounds=out)

if __name__=='__main__':
    print(json.dumps([check(D,A) for D,A in examples],indent=2))
