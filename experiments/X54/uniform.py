"""Check uniform congruences by traversing the whole odd window."""
from math import gcd, isqrt, lcm, log
from height import factor_table, divisors
import json


def build(X):
    U=isqrt(X)
    # alpha=(sqrt(13/3)-1)/2, R<=alpha*sqrt(X) iff 6R*sqrt(X) <= 5X-6R^2.
    R=next(a-1 for a in range(1,U+1) if 5*X<6*a*a or (5*X-6*a*a)**2 < 36*a*a*X)
    F=factor_table(X)
    mu={1:1}
    corrections=[]
    D=1
    Dold=1
    for d in range(3,U+1,2):
        p=F[d]
        mu[d]=0 if d%(p*p)==0 else -mu[d//p]
        if p==d:
            t=d
            while 3*t*d<=X:
                t*=d
            Dold*=t
            D*=t if d<=R else d
            if d>R and t>d:
                corrections.append(d)
    weights={d:D*v for d,v in mu.items()}
    modbits=[]
    for ell in corrections:
        x=3*ell*ell
        assert X<2*x<=2*X
        m=1
        for t in range((X//(2*ell)+1)|1,X//ell+1,2):
            if t!=3*ell:
                m=lcm(m,t)
        m*=ell
        g=gcd(x,m)
        assert D%g==0 and m%(ell*ell)!=0
        c=D//g * pow(m//g,-1,x//g) % (x//g)
        # Use the symmetric lift to reduce the finite coefficient.
        if 2*c>x//g:
            c-=x//g
        weights[ell]+=c*m
        modbits.append(m.bit_length())
    checked=0
    for x in range((X//2+1)|1, X+1, 2):
        if F[x]!=x:
            checked+=1
            assert sum(weights[d] for d in divisors(x,F) if d<=U)%x==0
        else:
            assert weights[1]%x!=0
    mx=max(map(abs,weights.values()))
    return dict(X=X,U=U,R=R,checked=checked,corrected=corrections,
                modbits=modbits,old_bits=Dold.bit_length(),bits=mx.bit_length(),
                normalized=round(log(mx)/X**.5,6))


if __name__=='__main__':
    print(json.dumps([build(n) for n in (1600,10000,65536,100000,250000,400000,600000,1000000)],indent=2))
