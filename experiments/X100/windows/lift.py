"""Test parity lifting, removing forbidden primes and exact dyadic moments."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import gcd, log, sqrt
from pathlib import Path
from random import Random
from subprocess import check_call, check_output
from tempfile import TemporaryDirectory
import json
import os
import sys
from ap import primes, slow

small=[(6,12,1,4,9),(7,15,3,6,11),(7,15,5,4,11)]
domain=[(22,27,1,12,17),(24,32,1,14,19),(26,35,1,16,20)]
transfer=[(12,31,3,12,19),(9,29,5,9,17),(15,30,1,13,18)]
orders=[1,2,4,8,16]


def moments(exe,cfg,check):
    b,x,d,lo,hi=cfg
    X,B=1<<x,1<<b
    rows=iter(check_output([exe],input=' '.join(map(str,cfg))+'\n',text=True).splitlines())
    shape=list(map(int,next(rows).split()[1:]))
    obj={'parameters':[b,x,d,lo,hi],'count_by_number_of_primes':shape,'moments':[]}
    if check:
        band=primes(B)
        valid=[n for n in range(1,X+1) if gcd(n,2*d)==1 and slow(n,band,1)]
        assert len(valid)==sum(shape)
    for i in reversed(range(lo,hi+1)):
        q,peak_mass=map(int,next(rows).split()[1:])
        assert q==d<<i
        h=sqrt(log(q)*log(log(q)))
        regime=3*h<=log(B)<=6*h and log(d)<=log(q)/40000 and q<=X and log(X)<=2.05*log(q)
        case={'q':q,'domain':regime,'max_mass':peak_mass,'variants':[]}
        if check:
            counts=Counter(n%(2*q) for n in valid)
            actual=Counter(abs(counts[t]-counts[t+q]) for t in range(1,q) if gcd(t,q)==1)
        for tag in range(4):
            line=next(rows)
            a,l,r,*vals=map(int,line.split()[1:])
            freq=dict(zip(vals[::2],vals[1::2]))
            phi=sum(freq.values())
            assert phi==(1<<(i-1))*(d-1 if d>1 else 1)
            assert sum(v*c for v,c in freq.items())<=sum(shape)
            if tag==0:
                if check:
                    assert freq==actual
                    assert peak_mass==max(counts[t]+counts[t+q] for t in range(1,q) if gcd(t,q)==1)
                assert abs(l-r)==max(freq)
            numerators=[sum(v**(2*k)*c for v,c in freq.items()) for k in orders]
            normalized=[round((s/phi)**(1/(2*k))/sqrt(X/q),8) for k,s in zip(orders,numerators)]
            view={'L_over_sqrt_T':normalized,'max':max(freq),'max_residue':a,'real_at_residue':[l,r],
                  'sha':sha256(line.encode()).hexdigest()[:20]}
            if tag==0:view['sum_powers']=numerators
            case['variants'].append(view)
        obj['moments'].append(case)
    assert next(rows,None) is None
    return obj


def yn(n,B,K):
    return n!=0 and slow(abs(n),band(B),K)


@lru_cache(None)
def band(B):
    return primes(B)


def strip_series(n,B,K):
    """Coefficient of the Euler-product inverse for all banned primes."""
    def seek(n,i):
        s=int(yn(n,B,1))
        for j in range(i,len(pr)):
            if n%pr[j]==0:s-=seek(n//pr[j],j)
        return s
    pr=[p for p in band(B) if K%p==0]
    return seek(n,0)


def inverse_check(rng):
    mismatch=0
    for i in range(960):
        B=rng.choice([13,30,50,67,130])
        u,v=rng.sample(band(B),2)
        K=u*v
        n=rng.randrange(1,50000) if i<480 else u**(i%4+1)*v**(i%3)
        val=yn(n,B,K)
        assert strip_series(n,B,K)==val
        # Keeping only the squarefree part of the reciprocal changes the answer.
        wrong=sum(sign*int(yn(n//h,B,1)) for h,sign in [(1,1),(u,-1),(v,-1),(K,1)] if n%h==0)
        mismatch+=wrong!=val
    return {'terms':960,'wrong_squarefree':mismatch}


def sign(t):return 1-2*(t%2)


def parity_check(rng):
    """All four characters, all four children. Check even determinants at real addresses."""
    nonzero,bad,even,forced,controlled=0,0,0,0,0
    first=None
    for i in range(256):
        M=rng.choice([2,3,4,5])
        a=rng.randrange(2,17)
        ap=rng.randrange(a)
        delta=a-ap
        even+=delta%2==0
        T=1<<rng.randrange(4)
        Q=rng.choice([1,3,5])
        tau=rng.randrange(Q)
        B=rng.choice([60,80,120])
        K=rng.choice([1,11,13])
        W=4*M
        C,D,C1,D1=[rng.randrange(-300,300)|1 for _ in range(4)]
        D,D1=2*(D%20+1),2*(D1%20+1)
        direct=[0]*4
        naive=[0]*4
        signed=[0]*4
        for v in range(-W,W):
            for w in range(-W//2,W//2):
                if (T*(v+2*w)-tau)%Q:continue
                X,Y=v+a*w,v+ap*w
                P=yn(C+D*T*X,B,K)*yn(C1+D1*T*Y,B,K)
                direct[2*(v%2)+w%2]+=P
                naive[2*(X%2)+Y%2]+=P
                nonzero+=P
        for r in range(Q):
            for s in range(Q):
                if (T*(r+2*s)-tau)%Q:continue
                for m in range((-W-r+Q-1)//Q,(W-r+Q-1)//Q):
                    for n in range((-W//2-s+Q-1)//Q,(W//2-s+Q-1)//Q):
                        x,y=m+a*n,m+ap*n
                        assert (x-y)%delta==0
                        V=x*Q+r+a*s
                        V1=y*Q+r+ap*s
                        ok=yn(C+D*T*V,B,K)*yn(C1+D1*T*V1,B,K)
                        if not ok:continue
                        for lam in range(4):
                            f,g=divmod(lam,2)
                            num=(g-f*ap)*x+(f*a-g)*y
                            assert num%delta==0
                            signed[lam]+=sign(f*r+g*s+num//delta)
        for mask in range(4):
            f,g=divmod(mask,2)
            assert sum(sign(f*(u//2)+g*(u%2))*v for u,v in enumerate(signed))==4*direct[mask]
        if direct!=naive:
            bad+=1
            if delta%2==0:
                forced+=1
                if not first:first=[a,ap,M,T,Q,tau,B,K,C,D,C1,D1,direct,naive]
        # At least one of the two factors in every term of (6) must alternate.
        for lm in [1,2,3]:
            f,g=divmod(lm,2)
            for j in range(delta):
                nums=g-f*ap+2*j,f*a-g-2*j
                ds=[2*delta//gcd(num,2*delta) for num in nums]
                assert any(v%2==0 and delta%(v//2)==0 for v in ds)
                controlled+=1
    return dict(cases=256,even=even,nonzero=nonzero,frequency=controlled,
                wrong_direct_coordinates=bad,wrong_with_even_delta=forced,first=first)


def main(full):
    rng=Random(2030699)
    obj=dict(orders=orders,parity=parity_check(rng),reciprocal=inverse_check(rng))
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'lift'
        check_call([os.environ.get('CXX','c++'),'-O3','-std=c++17',Path(__file__).with_suffix('.cpp'),'-o',exe])
        obj['small']=[moments(exe,c,True) for c in small]
        if full:
            obj['domain']=[moments(exe,c,False) for c in domain]
            obj['transfer']=[moments(exe,c,False) for c in transfer]
    print(json.dumps(obj,sort_keys=True,separators=(',',':')))


if __name__=='__main__':
    main(len(sys.argv)>1 and sys.argv[1]=='full')
