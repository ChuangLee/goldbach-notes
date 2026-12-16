"""逐模复算 TERMINAL (T6), (T8)。"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from math import gcd,prod,sqrt
from pathlib import Path
import json

@lru_cache(None)
def phi(n):
    return sum(gcd(a,n)==1 for a in range(n))


@lru_cache(None)
def mu(n):
    sign=1
    p=2
    while p*p<=n:
        if n%p==0:
            n//=p
            sign=-sign
            if n%p==0:return 0
        p+=1
    return sign if n==1 else -sign


@lru_cache(None)
def c(M,a):
    return sum(d*mu(M//d) for d in range(1,M+1) if M%d==0 and a%d==0)


def check_R(cnt,errs):
    for Q in range(1,65):
        for d in range(1,36):
            M=d*Q
            rhs=F(Q*mu(d)**2*int(gcd(Q,d)==1),phi(Q)*phi(d))
            allowed=[a for a in range(M) if gcd(a,d)==1]
            lhs=sum((F(c(M,a),phi(M))**2 for a in allowed),F())
            assert lhs==rhs,(Q,d,lhs,rhs)
            cnt['T8_orthogonal_moduli']+=1
            if lhs==0:
                cnt['T8_zero']+=1
            units=sum((F(c(M,a),phi(M))**2 for a in allowed if gcd(a,Q)==1),F())
            alln=F(M,phi(M))
            if lhs!=units:
                errs.setdefault('impose_unit_mod_Q',dict(Q=Q,d=d,actual=str(lhs),wrong=str(units)))
            if lhs!=alln:
                errs.setdefault('drop_unit_mod_d',dict(Q=Q,d=d,actual=str(lhs),wrong=str(alln)))
            if gcd(Q,d)>1 and mu(d)!=0:
                errs.setdefault('overlapping_denominator',dict(Q=Q,d=d,actual=str(lhs),
                           wrong=str(F(Q,phi(Q)*phi(d)))))


@lru_cache(None)
def tau_k(d,k):
    if k==1:return 1
    return sum(tau_k(d//u,k-1) for u in range(1,d+1) if d%u==0)


def check_weights(cnt):
    for shape in [(101,), (23,37),(7,11,13),(3,5,7,11)]:
        lengths=[range(1,i+1) for i in shape]
        s=len(shape)
        K=prod(shape)
        dist=Counter(prod(a) for a in product(*lengths))
        for d in range(1,120):
            for D in [1,2,6]:
                dt=d//gcd(d,D)
                direct0=sum(v for m,v in dist.items() if d and (m*D)%d==0)/K
                direct1=sum(v*sqrt(K/m) for m,v in dist.items() if (m*D)%d==0)/K
                assert direct0<=tau_k(dt,s)/dt+1e-13
                assert direct1<=2**s*tau_k(dt,s)/dt+1e-13
                cnt["T6_weighted_divisibility"]+=1


def main():
    counts=Counter()
    errors={}
    check_R(counts,errors)
    check_weights(counts)
    assert len(errors)==3
    obj={"checks":counts,"negative_controls":errors,"status":"ok"}
    s=json.dumps(obj,indent=2,sort_keys=True)+'\n'
    Path(__file__).with_suffix('.json').write_text(s)
    print(s,end='')


if __name__=='__main__':
    main()
