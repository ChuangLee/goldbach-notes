"""Recover ordered counts from one signed unmarked total and marked local residues."""
from collections import Counter
from math import isqrt
import json


def setup(X):
    F=list(range(X+1))
    for d in range(2,isqrt(X)+1):
        if F[d]==d:
            for t in range(d*d,X+1,d):
                if F[t]==t:
                    F[t]=d
    return F


def coeffs(X,F):
    U=isqrt(X)
    mu={1:1}
    powers={}
    for d in range(3,U+1,2):
        a=F[d]
        mu[d]=0 if d%(a*a)==0 else -mu[d//a]
        if d==a:
            q=a
            while q*a<=X:
                q*=a
            powers[a]=q
    return {d:w for d,w in mu.items() if w},powers


def observe(X,N,P,F):
    U=isqrt(X)
    M=1<<X.bit_length()
    A=Counter()
    mu,powers=coeffs(X,F)
    R={a:0 for a in powers}
    B={p:0 for p in P}
    assert len(B)==len(P) and N%2==0
    for d,w in mu.items():
        for p in P:
            if p%d==N%d:
                A[d]+=1
                B[p]+=w
    C=sum(A[d]*w for d,w in mu.items())
    assert 16*M*max(1,len(P))*U < X**3 # |smooth contribution| < 1/4.
    touched=0
    for p in P:
        x=N-p
        assert X<2*x<=2*X and x%2
        a=(pow(x,3,M)+M//2)%M-M//2
        for ell,Q in powers.items():
            if x%ell or not B[p]:
                continue
            touched+=1
            t=x
            while t%ell==0:
                t//=ell
            e3=(x//t)**3
            R[ell]=(R[ell]+(Q**3//e3)*(a*B[p]*pow(t,-3,e3)%e3))%(Q**3)
    return C, [(R[a],powers[a]**3) for a in powers], touched


def decode(X,C,primary):
    M=1<<X.bit_length()
    scale=16*M
    fixed=sum((scale*r)//q for r,q in primary)
    assert 16*len(primary)<scale
    carry=(fixed+scale//2)//scale
    wrong=(C-sum(r*pow(q,-1,M) for r,q in primary))%M
    return (wrong+carry)%M,carry,wrong


def trial(X,N,anti=False):
    F=setup(X)
    P=[p for p in range(X//2+1,X+1) if p==F[p] and X<2*(N-p)<=2*X]
    if anti:
        P=[p for p in P if F[N-p]!=N-p]
    C,R,k=observe(X,N,P,F)
    count,carry,control=decode(X,C,R)
    direct=sum(F[N-p]==N-p for p in P)
    assert count==direct
    return dict(X=X,N=N,anti=anti,input=len(P),C=C,marked_terms=k,
                active_moduli=sum(bool(a) for a,b in R),carry=carry,without_carry=control,
                recovered=count,direct=direct)


if __name__=='__main__':
    cases=[(1600,2400),(1600,2400,True),(10000,15000),(65536,98304),
           (100000,158122),(100000,158122,True),(250000,390000)]
    print(json.dumps([trial(*a) for a in cases],indent=2))
