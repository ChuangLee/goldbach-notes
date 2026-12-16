#!/usr/bin/env python3
"""X98. Exact K=4 transition. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,prod
from pathlib import Path
import json

N,d=27,12
a,b,L=1437,1438,100000
B=16*L
Q=10**12
G=12*B**4*Q
# Inverse of the degree-4 Bernstein evaluation at 0,1/4,1/2,3/4,1, times 72.
C=((72,0,0,0,0),(-78,288,-216,96,-18),(52,-256,480,-256,52),(-18,96,-216,288,-78),(0,0,0,0,72))
def twice(P):
    return [[sum(C[i][h]*p[h] for h in range(5)) for i in range(5)] for p in zip(*P)]
def box(P):
    t=twice(twice(P))
    return min(map(min,t)),max(map(max,t))
def ceil(x):
    return -(-x//1)
def signed_bound(x,scale=Q):
    return ceil(x*scale)

def check_polynomials():
    for i in range(5):
        for j in range(5):
            assert sum(C[i][r]*comb(4,j)*r**j*(4-r)**(4-j) for r in range(5))==72*4**4*(i==j)
def read():
    W={}
    for s in Path(__file__).with_name('phase4.txt').read_text().splitlines():
        *t,w=map(int,s.split())
        T=tuple(t)
        assert len(T)==4 and T==tuple(sorted(t)) and min(t)>=1 and max(t)<d
        assert T not in W and N-3<=sum(T)<=N
        W[T]=w
    for T in product(range(1,d),repeat=4):
        if N-3<=sum(T)<=N:assert tuple(sorted(T)) in W
    return W
def verify4(W):
    cap=F(0)
    for t,w in W.items():
        # Equalize the free variables under box constraints.
        M=N+F(b,L)
        for i in range(4):
            z=t[i]
            m=t.count(z)
            others=[x+int(x<z) for x in t if x!=z]
            v=(M-sum(others))/m
            if z<=v<=z+1:
                cap=max(cap,F(abs(w),Q)*prod(others)*v**m)
                break
        else:raise AssertionError(t)
    return cap
@lru_cache(None)
def logr(u):
    # Upper bound for Q max(0,log(d/u)).
    assert u>0
    if u>=d:return 0
    v=F(d-u,d+u)
    return ceil(2*Q*(sum(v**(2*i+1)/(2*i+1) for i in range(24))+v**49/(49*(1-v*v))))
@lru_cache(None)
def pairs(J):
    return [(x,y,J-x-y) for x in range(1,d) for y in range(1,d) if 0<=J-x-y<=1]
@lru_cache(None)
def triples(S,J):
    # Shift q and counts of fully and partially permitted third indices.
    z=J-d
    return [(x,y,t,J-x-y-t,sum(i>z for i in (x,y,t)),sum(i==z for i in (x,y,t))) for x,y,t in product(range(1,d),repeat=3) if 0<=J-x-y-t<=2] if S else []
def nodes(S,J):
    # J=N-S when the fractional part of s belongs to [0,mu], else N-S-1.
    for i in range(5):
        mu=4*(4*a+(b-a)*i)
        row=[]
        for j in range(5):
            g=mu*j//4 if J==N-S else mu+(B-mu)*j//4
            s=B*S+g
            T=B*N+mu-s
            f=T-B*J
            assert 0<=f<=B
            row.append((s,T,g,f))
        yield row
def verify(W):
    def w(*t):return W[tuple(sorted(t))]
    cap={'short2':0,'long2_residual':0,'long3':0}
    ct=dict.fromkeys(cap,0)
    for S in range(2*d):
        for J in (N-S,N-S-1):
            P=list(nodes(S,J))
            if S<d:
                coeff=[[0,0] for _ in range(3)]
                for x,y,z,q,m,l in triples(S,J):
                    coeff[q][0]+=w(S,x,y,z)*(2-m)
                    coeff[q][1]-=w(S,x,y,z)*l
                def short(s,T,g,f):
                    v=(f*f,B*B+2*B*f-2*f*f,(B-f)**2)
                    u=(0,B*B-f*f,(B-f)**2)
                    val=s*T*sum(v[i]*p+u[i]*r for i,(p,r) in enumerate(coeff))
                    upper=12*B**3*((B-f)*logr(J-d)+f*logr(J+1-d))
                    return val,upper
                vals=[[short(*p) for p in row] for row in P]
                hi=box([[x for x,y in row] for row in vals])[1]
                lo=box([[x-y for x,y in row] for row in vals])[0]
                cap['short2']=max(cap['short2'],hi,-lo)
                ct['short2']+=1
                continue
            if J>=d:
                coeff=[[0,0],[0,0]]
                for x,y,i in pairs(S):
                    for u,v,j in pairs(J):
                        coeff[i][j]+=w(x,y,u,v)
                def long(s,T,g,f):
                    return G+3*s*T*sum(coeff[i][j]*(g,B-g)[i]*(f,B-f)[j] for i,j in product(range(2),repeat=2))
                z=box([[long(*p) for p in row] for row in P])
                cap['long2_residual']=max(cap['long2_residual'],*map(abs,z))
                ct['long2_residual']+=1
            for U,V,_ in pairs(J):
                if U>V:continue
                coeff=[0,0]
                for x,y,i in pairs(S):coeff[i]+=w(x,y,U,V)
                def single(s,T,g,f):
                    u2=T if U==V else 2*min(B*(U+1),T-B*V)
                    return -3*s*u2*(2*T-u2)*(coeff[0]*g+coeff[1]*(B-g))
                z=box([[single(*p) for p in row] for row in P])
                cap['long3']=max(cap['long3'],*map(abs,z))
                ct['long3']+=1
    cap={k:F(z,72**2*G*(2 if k=='long3' else 1)) for k,z in cap.items()}
    cap['shape4']=verify4(W)
    return cap,ct
def counts(m):
    return [sum((F(1,comb(n,i))+F(1,2**(n-i+1)))/i for i in range(1,n+1))/(n+1) for n in range(1,m+1)]
def root():
    # A+B=C. A series truncated to i+j<=m. Positive tail.
    m=150;cn=counts(m)
    out=[]
    for r in (444208003382,444208003383):
        D=F(r,Q)
        assert N+F(a,L)<d/D<N+F(b,L)
        beta=3-1/D
        y=(1-2*D)/(1-D)
        A=F(2,3)*sum(c*beta**(n+1) for n,c in enumerate(cn,1))
        B0=2*sum(y**n/n for n in range(1,m+1))
        lower=A+B0
        upper=lower+beta**(m+2)/(1-beta)+2*y**(m+1)/((m+1)*(1-y))
        assert upper<1 if not out else lower>1
        out.append(dict(D_e12=r,lower_e16=lower*10**16//1,upper_e16=ceil(upper*10**16)))
    return out
def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    check_polynomials()
    W=read()
    cap,ct=verify(W)
    assert cap['long2_residual']<F(1,50000)
    assert max(cap[k] for k in cap if k!='long2_residual')<F(986,1000)
    print(json.dumps(dict(cells=len(W),panels=ct,caps_e12={k:signed_bound(v) for k,v in cap.items()},root=root()),indent=2))
if __name__=='__main__':main()
