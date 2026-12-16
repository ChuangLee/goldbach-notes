"""Exact principal polynomial identities, degree-rank checks and Gale tests.
Uses Python 3.11 standard library. Run python3.11 -B verify.py > verify.json.
"""
from itertools import product, combinations
from fractions import Fraction as F
import json


def mul(z,w):
    a,b=z
    c,d=w
    return (a*c-b*d,a*d+b*c)


def norm2(z):
    return z[0]**2+z[1]**2


def detadj(diag, cyclic):
    # Hermitian matrix diagonal and positions (23,31,12). All entries
    # are integers or Gaussian integers after homogenous rescaling.
    p=mul(mul(*cyclic[:2]),cyclic[2])
    det=diag[0]*diag[1]*diag[2]+2*p[0]-sum(x*norm2(z) for x,z in zip(diag,cyclic))
    diagonal, edges=[],[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        diagonal.append(diag[j]*diag[k]-norm2(cyclic[i]))
        a,b=mul(cyclic[j],cyclic[k])
        c,d=cyclic[i]
        edges.extend([a-diag[i]*c,-b-diag[i]*d])
    return det,diagonal+edges


def B(d,x):
    h=512
    p,q=x.numerator,x.denominator
    if d==4:
        D=8*h*q*q
        a=[h*(13*q*q-4*p*p),h*(8*p*p-16*p*q+6*q*q),h*(8*p*p+16*p*q+6*q*q)]
        w=[(0,0),(8*q*q,0),(8*q*q,0)]
        expected=F(3)-F(2,h*h)
    else:
        assert d==8
        T=p*p-2*q*q
        S=4*T*T+q**4
        D=4*h*h*q**4
        a=[h*h*(2*S+12*T*q*q),h*h*(2*S-12*T*q*q),h*h*(9*q**4-S)+9*p*p*q*q]
        w=[(4*h*p*q*T*c,2*h*p*q**3*c) for c in (1,2,2)]
        expected=F(9,4)
    det,adj=detadj(a,w)
    assert F(sum(adj[:3]),D*D)==expected and sum(a)>0
    return det,adj


def modrank(rows,prime=1000000007):
    basis={}
    piv=[]
    for row in rows:
        v=[x%prime for x in row]
        for i in range(len(row)):
            if v[i]==0:
                continue
            if i not in basis:
                piv.append(v[i])
                inv=pow(v[i],-1,prime)
                basis[i]=[x*inv%prime for x in v]
                break
            v=[(x-v[i]*a)%prime for x,a in zip(v,basis[i])]
    return len(basis),piv


def exceptional(d):
    positive=[F(1),F(17,10),F(2)] if d==4 else [F(4,5),F(1),F(7,5),F(8,5),F(183,100),F(2)]
    points=[-x for x in positive[::-1]]+[F(0)]+positive
    signs=[1 if B(d,x)[0]>0 else -1 if B(d,x)[0]<0 else 0 for x in points]
    assert signs==[-1 if i%2==0 else 1 for i in range(3*d//2+1)]
    rank,piv=modrank([B(d,x)[1] for x in range(-d//2,d//2+1)])
    assert rank==d+1
    return dict(degree=d,points=list(map(str,points)),signs=signs,
                number_simple_roots=len(points)-1,adj_rank=rank,pivots=piv)


def gale():
    # Independently compare the union of all upper facets' subsets with
    # avoidance of a full alternating circuit on the interior support.
    cases=0
    for N in range(3,15):
        for L in range(1,(N-1)//2+1):
            def mask(S):
                return sum(1<<i for i in S)
            upper=[]
            for S in combinations(range(N),2*L):
                if all(sum(j>i for j in S)%2==1 for i in range(N) if i not in S):
                    upper.append(mask(S))
            allowed=set()
            for m in upper:
                t=m
                while t:
                    allowed.add(t)
                    t=(t-1)&m
            allowed.add(0)
            for m in range(1<<N):
                a=0
                old=-2
                for j in range(1,N-1):
                    if m&(1<<j) and j>old+1:
                        old=j
                        a+=1
                assert (m in allowed)==(a<L)
                cases+=1
    return cases


def arithmetic():
    for d in range(1,4097):
        k=d//4
        L=d-k
        t=(2*L-1-d)//2
        assert 3*(t+1)>=L
        assert (3*(t+1)==L)==(d%4==0)
        assert 2*t+d<=2*L-1 and 2*(k+1)<=2*L
        assert d-(L-k-2)==2*k+2
        assert L-k-2<=2*k+1
    return 4096


if __name__=='__main__':
    print(json.dumps(dict(boundaries=arithmetic(),subsets=gale(),
                          examples=[exceptional(d) for d in (4,8)]),indent=2))
