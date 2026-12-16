"""Exact CRT construction of the two small roots at the origin. Synthetic inputs only."""
from fractions import Fraction
from math import gcd
import json


def ceil_root(n,d):
    l,h=0,n
    while h-l>1:
        m=(l+h)//2
        if m**d>=n:
            h=m
        else:
            l=m
    return h


def value(poly,x):
    y=0
    for c in reversed(poly):
        y=y*x+c
    return y


def multiply(left,right):
    result=[0]*(len(left)+len(right)-1)
    for i,c in enumerate(left):
        for j,a in enumerate(right):
            result[i+j]+=c*a
    return result


def mod2(a,b):
    while a.bit_length()>=b.bit_length():
        a ^= b<<(a.bit_length()-b.bit_length())
    return a


def nearest_in_class(target,residue,step):
    return residue+step*((target-residue+Fraction(step,2))//step)


def sign(y):
    return int(y>0)-int(y<0)


def one_case(N):
    d=5
    ell=1009
    A=128
    P=30
    C=P*ell
    assert gcd(N,C)==1
    m0=ceil_root(N,d)
    m=m0+int(m0%ell==0)
    assert m>=4*d*A and gcd(m,N*ell)==1
    leading=(P//2)*3**100
    rootfree=next(x for x in range(A+2) if
        all((leading*a**d+x*a+1)%ell for a in [*range(1,A+1),m]))
    beta=0b100101
    assert all(mod2(beta,j) for j in range(2,8))
    out=[]
    for field,constant,lin,G in ((1,ell,0,[7,-3]),(2,1,rootfree,[-4,11])):
        roots=[Fraction(0)]+[Fraction(2*i-2+field,4*d) for i in range(2,d+1)]
        target=[leading]
        for u in roots:
            target=multiply(target,[-A*u,1])
        pre=[constant]
        for j in range(1,d):
            residue=next(x for x in range(C)
                         if x%2==(beta>>j)&1 and x%(P//2)==0
                         and x%ell==(lin if j==1 else 0))
            pre.append(nearest_in_class(target[j],residue,C))
        pre.append(leading)
        raw=value(pre,m)
        k=nearest_in_class(Fraction(raw,N),raw*pow(N,-1,m*C)%(m*C),m*C)
        assert 1<=k<2*leading and gcd(k,C)==1
        assert (k*N-raw)%(m*C)==0
        delta=(k*N-raw)//(m*C)
        assert 2*abs(delta)<=N
        whole=abs(delta)
        digits=[]
        for _ in range(d-2):
            digits.append(sign(delta)*(whole%m))
            whole//=m
        digits.append(sign(delta)*whole)
        assert 2*abs(digits[-1])<=m*m and value(digits,m)==delta
        correction=[0]+[C*x for x in digits]+[0]
        f=[a+b for a,b in zip(pre,correction)]
        for j,c in enumerate(multiply([0,-C*m,C],G)):
            f[j]+=c
        assert value(f,m)==k*N
        assert f[0]==constant and f[-1]==leading and gcd(constant,leading)==1
        assert [x%2 for x in f]==[(beta>>j)&1 for j in range(d+1)]
        assert all(gcd(value(f,a),P)==1 for a in range(P))
        assert value(f,0)==constant
        assert all(value(f,a)%ell for a in range(1,A+1))
        if field==1:
            assert all(x%ell==0 for x in f[:-1]) and f[0]%(ell*ell)!=0
        error=sum(abs(f[j]-target[j])*A**j for j in range(d+1))/(leading*A**d)
        assert error<Fraction(1,2**40)
        radius=Fraction(1,2**38)
        signs=[[sign(value(f,A*(u-radius))),sign(value(f,A*(u+radius)))] for u in roots]
        assert all(a*b==-1 for a,b in signs)
        out.append({"field":field,"coefficients_low_first":f,
                    "k":k,"constant":constant,"highest_correction_digit":digits[-1],
                    "sign_pairs":signs, "uniform_error_lt_2^-40":True})
    return {"N":N,"d":d,"ell":ell,"A":A,"P0":P,"initial_m":m0,"m":m,
            "gcd_m_P0":gcd(m,P),"lambda":rootfree,"fields":out}


if __name__=="__main__":
    print(json.dumps([one_case(n) for n in [1000000007*1000000009,(8*1009)**5-1]],indent=2))
