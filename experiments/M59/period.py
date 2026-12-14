"""Exact local recurrence. The only primality inputs here are the certified example primes."""
from collections import Counter
from fractions import Fraction
from math import gcd,lcm,prod
from sieve import primes,hit


def positions(x):
    return [(x,1,-11),(2*x+11,2,11),(x+6,1,7),(2*x+5,2,-7)]


def explicit(x,E):
    """Check all odd multiples directly, without classifying the cofactor."""
    n=3*x+11
    out=[]
    for i,(u,a,t) in enumerate(positions(x)):
        assert all(u%q for q in primes(E))
        for q in primes(21*E):
            if u%q:continue
            for d in range(2,E+1):
                if d==3:continue
                for c in range(1,d):
                    if gcd(c,d)!=1:continue
                    h=2*(c*n//(2*d*q))+1
                    v=q*h
                    if q<v<n-1 and abs(d*v-c*n)<=5*d:
                        out.append([i,d,c,q,(a*d*v-3*c*u)//q])
    return sorted(out)


def make(case):
    z=case['seed']
    n=int(case['N'])
    x=(n-11)//3
    E,c,q,p=[z[k] for k in ('E','c','q','p')]
    H=2*lcm(*range(1,E+1))*q*p
    fixed=explicit(x,E)
    assert fixed==[[1,47,37,199,-3],[3,47,37,211,3]]
    residues={}
    for ell in primes(21*E):
        if H%ell==0:continue
        banned=set()
        for u,a,t in positions(x):
            for d in range(2,E+1):
                if d==3:continue
                m=2*a*d
                r=u*pow(ell,-1,m)%m
                if hit(a,t,5,d,r,ell):
                    banned.add(-u*pow(a*H,-1,ell)%ell)
                    break
        if banned:residues[str(ell)]=sorted(banned)
    P=prod(map(int,residues))
    allowed=prod(int(r)-len(bs) for r,bs in residues.items())
    assert all(0 not in bs for bs in residues.values())
    # Shift far enough that each of the ten endpoints has its own new, large proper divisor.
    mod=prod(r for r in primes(21*E) if H%r)
    j=0
    witnesses=[]
    for i,r in enumerate(pr for pr in primes(1200) if pr>21*E):
        if i>=10:break
        row=i//2
        a=i%2+1
        u=a*x+(2*row if a==1 else 11-2*row)
        j+=mod*((-u-a*H*j)*pow(a*H*mod,-1,r)%r)
        mod*=r
        witnesses.append(r)
    assert j>0 and explicit(x+j*H,E)==fixed
    y=x+35*H
    near=[next(r for r in primes(20000) if u%r==0)
          for i in range(0,10,2) for u in (y+i,2*y+11-i)]
    assert explicit(y,E)==fixed
    v=(3*c*(n-x)-3*q)//(2*E)
    assert (v+n-x)%(p*q)==0
    return dict(N=str(n),x=str(x),v=str(v),signature=fixed,common_sum=str(v+n-x),
                H=str(H),classes=residues,P=str(P),allowed=str(allowed),
                density=round(float(Fraction(allowed,P)),12),
                histogram=dict(sorted(Counter(map(len,residues.values())).items())),
                near=dict(index=35,N=str(n+3*35*H),divisors=near),
                twin=dict(index=str(j),period=str(mod),primes=witnesses,N=str(n+3*j*H)))
