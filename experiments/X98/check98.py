#!/usr/bin/env python3
"""Checks by direct simplex moments and direct interval intersections."""
from math import comb,factorial,prod
from fractions import Fraction as F
from itertools import product,permutations,combinations
from functools import lru_cache
from pathlib import Path
import json
import moments93 as mm

def compositions(k,n):
    for B in combinations(range(1,n),k-1):
        yield (0,)+B+(n,)
@lru_cache(None)
def assignments(r,n):
    return tuple(sorted(set(permutations(r+(0,)*(n-len(r))))))
@lru_cache(None)
def single(x,r,D,eta):
    # Direct inclusion-exclusion over subsets. No generating series.
    h=len(r);s=F(0)
    if x<=0:return s
    for flag in product((0,1),repeat=h):
        y=[D if a else eta for a in flag]
        u=x-sum(y)
        if u<=0:continue
        z=F(0)
        for I in product(*[range(t+1) for t in r]):
            m=h-1+sum(I)
            z+=u**m*prod(comb(t,j)*b**(t-j)*factorial(j) for t,j,b in zip(r,I,y))/factorial(m)
        s+=(-1)**sum(flag)*z
    return s/D**sum(r)
def raw(t,D,N,W,eta):
    total=F(0);k=len(t)
    for n in range(max(N-2,k),N+1):
        for ends in compositions(k,n):
            pieces=list(zip(ends,ends[1:]))
            mult=F(factorial(n),prod(b-a for a,b in pieces))
            for (m,p),w in W.items():
                if m!=n:continue
                v=F(0)
                for r in assignments(p,n):
                    v+=prod(single(x,tuple(sorted(r[a:b])),D,eta) for x,(a,b) in zip(t,pieces))
                total+=v*w*mult
    return total*prod(t)
def momentcheck(ex):
    D,N,R,W=mm.unpack(ex)
    eta=F(1,10**15)
    error=eta*sum(n*(2*n-1)*abs(v)*n**len(s) for (n,s),v in W.items())
    tested=0;cells=0;sizes=[]
    for k in range(1,N+1):
        for m in range(4):
            if k==1:
                panels=[((F(1),),)] if m==2 else []
            else:panels=mm.chart(k,D,m)
            for j,V in enumerate(panels):
                a,scale,_=mm.values(V,D,m,N,R,W)
                for q in a:assert sum((q>>(4*i))&15 for i in range(k))==N+R
                t=tuple(sum(q)/k for q in zip(*V))
                value=F(sum(a.values()),scale*k**(N+R))
                assert value==mm.evalat(t,D,m,N,R,W)
                cells+=1
                if j:continue
                assert raw(t,D,N,W,F(0))==value
                cut=raw(t,D,N,W,eta)
                assert abs(value-cut)<=error
                if k==1:peak=cut
                if k>1:assert abs(cut)<peak
                tested+=1
    single.cache_clear()
    return dict(D=str(D),charts=cells,direct_checks=tested,peak_eta=str(peak))
def volume(X,lo,hi):
    # Unnormalized projection measure, arbitrary intervals clipped at a third cut.
    if any(u>=v for u,v in zip(lo,hi)):return F(0)
    return sum((-1)**sum(i)*max(F(0),X-sum(h if flag else l for flag,l,h in zip(i,lo,hi)))**(len(lo)-1)
               for i in product((0,1),repeat=len(lo)))/factorial(len(lo)-1)
def phase():
    rows={}
    for r in Path(__file__).with_name('phase4.txt').read_text().splitlines():
        *b,q=map(int,r.split())
        for p in set(permutations(b)):rows[p]=F(q,10**12)
    D=F(4442080033823,10**13)
    M=12/D
    # Integrate by exact clipped boxes on both sides of a shifted breakpoint.
    def triple(X):
        T=M-X;A=T-12
        return X*T/6*sum(v*(2*volume(T,(i,j,k),(i+1,j+1,k+1))-3*volume(T,(i,j,max(k,A)),(i+1,j+1,k+1))) for (u,i,j,k),v in rows.items() if u==int(X))
    def double(X):
        T=M-X
        return X*T/4*sum(v*volume(X,(i,j),(i+1,j+1))*volume(T,(k,l),(k+1,l+1)) for (i,j,k,l),v in rows.items() if i+j<X<i+j+2 and k+l<T<k+l+2)
    def single(X,U):
        V=M-X-U
        return -X*U*V/2*sum(v*volume(X,(i,j),(i+1,j+1)) for (i,j,k,l),v in rows.items() if k==int(U) and l==int(V))
    measures=[F(0)]*3;counts=[0]*3
    for i in range(24):
        for h in ((M-27)/2,(M-26)/2):
            X=i+h
            if i<12:
                # rigorous interval for log
                a=max(F(0),(12-M+X+12)/(12+M-X-12))
                lo=2*sum(a**(2*j+1)/(2*j+1) for j in range(16))
                hi=lo+2*a**33/(33*(1-a*a))
                y=triple(X)
                measures[0]=max(measures[0],abs(y-lo),abs(y-hi))
                counts[0]+=1
            else:
                if M-X>12:
                    z=double(X)
                    measures[1]=max(measures[1],abs(1+z))
                    counts[1]+=1
                for j in range(1,12):
                    U=j+F(1,3)
                    if not 1<M-X-U<12:continue
                    measures[2]=max(measures[2],abs(single(X,U)))
                    counts[2]+=1
    caps=json.loads(Path(__file__).with_name('phase4.json').read_text())['caps_e12']
    vals=[-(-x*10**12//1) for x in measures]
    for key,x in zip(('short2','long2_residual','long3'),vals):assert x<=caps[key]
    return dict(M=str(M),tests=counts,max_e12=vals)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    print(json.dumps(dict(moments=[momentcheck(ex) for ex in mm.EXAMPLES],phase=phase()),indent=2))
