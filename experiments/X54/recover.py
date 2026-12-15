"""Recover an odd support from modular inverse moments. Python 3, no dependencies."""
from math import gcd, isqrt
from hashlib import sha256
import json
import random


def phi(d):
    return sum(gcd(j, d) == 1 for j in range(1,d+1))


def admissible(d):
    return d%2 and all(d%(p*p) for p in range(3,isqrt(d)+1,2))


def prime(n):
    return n>=2 and all(n%p for p in range(2,isqrt(n)+1))


def design(X, h):
    p0=(X//2+1)|1
    width=(X-p0)//2+1
    degrees=0
    mods=[]
    for d in range(1,isqrt(X)+1,2):
        if admissible(d):
            degrees+=h*phi(d)
            mods.append(d)
            if degrees>=width:
                break
    return p0,width,mods,degrees


def prepare(X, support, mods, h, m):
    q=1<<m
    S={d:{} for d in mods}
    for p in support:
        assert p%2 and X<2*p<=2*X
        inv=pow(p,-1,q)
        powers=[inv]
        for _ in range(h-1):
            powers.append(powers[-1]*inv%q)
        for d in mods:
            old=S[d].setdefault(p%d,[0]*h)
            for j, power in enumerate(powers):
                old[j]=(old[j]+power)%q
    return S


def binomial_polynomials(h,m):
    # x * product_{j=0}^{b-1}(x-1-2j) with constant coefficient omitted.
    q=1<<m
    coeff=[1]
    polys=[]
    for b in range(h):
        shift=2*b-bin(b).count("1")
        assert shift<m
        polys.append((coeff,shift))
        coeff=[(a-(2*b+1)*v)%q for a,v in zip([0]+coeff,coeff+[0])]
    return polys


def split(S, d, p0, h, polys, m):
    out=[0]*(d*h)
    q=1<<m
    for r,moments in S.items():
        v=[]
        for coeff,shift in polys:
            num=sum(a*b for a,b in zip(coeff,moments))%q
            assert num%(1<<shift)==0
            v.append((num>>shift)&1)
        bit=1
        while bit<h:
            for j in range(h):
                if not j&bit:
                    v[j]^=v[j|bit]
            bit*=2
        if d==1:
            jd=0
            hd=0
        else:
            jd=(r-p0)*pow(2,-1,d)%d
            hd=pow(h,-1,d)
        for t, val in enumerate(v):
            if val:
                p=pow(1+2*t,-1,2*h)
                j=((p-p0)//2)%h
                i=j+h*((jd-j)*hd%d)
                out[i]^=1
    return out


def recover(X, h, m, S):
    p0,width,mods,degrees=design(X,h)
    assert 0<h and not h&(h-1)
    assert set(mods)<=set(S)
    polys=binomial_polynomials(h,m)
    # Equations over F_2, represented by Python integers.
    rows={}
    for d in mods:
        vec=split(S[d],d,p0,h,polys,m)
        period=h*d
        for i,value in enumerate(vec):
            k=sum(1<<j for j in range(i,width,period))
            while k:
                pos=k.bit_length()-1
                if pos not in rows:
                    rows[pos]=k,value
                    break
                k^=rows[pos][0]
                value^=rows[pos][1]
            if not k:
                assert not value
    assert len(rows)==min(width,degrees)
    solution=0
    for i,(k,value) in sorted(rows.items()):
        if (bin(k&solution).count("1")^value)&1:
            solution|=1<<i
    P=[p0+2*i for i in range(width) if solution>>i&1]
    return P, len(rows)


def trial(X, support, label, h, m, original=None):
    p0,width,mods,degrees=design(X,h)
    assert degrees>=width
    S=prepare(X,support,mods,h,m) if original is None else original
    P,rank=recover(X,h,m,S)
    assert P==sorted(support)
    return dict(X=X,label=label,h=h,m=m,largest_d=max(mods),num_moduli=len(mods),
                all_classes=sum(mods),rank=rank,degree=degrees,
                inverse_moments_per_class=h,output_size=len(P),
                sha256=sha256(str(P).encode()).hexdigest())


def run():
    rng=random.Random(20261216)
    results=[]
    for X,m in [(512,128),(2048,256),(8192,526),(9761,432)]:
        odd=range((X//2+1)|1,X+1,2)
        cases=[("narrow-primes", [p for p in odd if 5*X<8*p<=7*X and prime(p)]),
               ("random-odd", [p for p in odd if rng.randrange(2)])]
        for label,P in cases:
            for h,bits in [(2,2),(1<<(m.bit_length()-2),m)]:
                results.append(trial(X,P,label,h,bits))
    return results


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
