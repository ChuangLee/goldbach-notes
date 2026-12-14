"""Solve the earlier-contact constraints in residue classes, not an interval of N."""
from functools import lru_cache
from math import gcd,isqrt
from itertools import chain
from collections import Counter


def primes(maximum):
    return [p for p in range(2,maximum+1) if all(p%d for d in range(2,isqrt(p)+1))]


def arms(u,a):
    x=u if a==1 else (u-11)//2
    return (x,x+6,2*x+11,2*x+5)


def increasing(a):
    return 3-2*a


@lru_cache(None)
def hit(a,t,R,d,r,label):
    """Return all admissible (numerator, k) for a fixed denominator and cofactor class."""
    result=[]
    for b in range(1,d):
        if gcd(b,d)!=1:continue
        T=a*d*R
        period=2*a*d
        low=-((T+b*t)//label)
        rem=(a*d-3*b*r-low)%period
        for k in range(low+rem,(T-b*t)//label+1,period):
            result.append((b,k))
    return tuple(result)


def seeds(a=2,K=3,D=49,R=5,lo=101):
    """Generate legal classes. The two label primes exceed the denominator."""
    s=increasing(a)
    A=list(primes(12*D))
    for E in range(32,D+1):
        for c in range(1,E):
            if gcd(c,E)>1 or gcd(a*E,3*c)!=1:continue
            total,rem=divmod(6*(a*E+3*c),K)
            if rem:continue
            for q in A:
                p=total-q
                if min(p,q)<lo or min(p,q)<=E or p==q or p not in A:continue
                if max(abs(11*c-K*q),abs(7*c-K*p))>a*E*R:continue
                base=6*a
                u=1+base*(-pow(base,-1,q)%q)
                u+=base*q*((-6*s-u)*pow(base*q,-1,p)%p)
                step=base*q*p
                for j in range(E):
                    if (3*c*(u//q)+s*K-a*E)%(2*a*E)==0:break
                    u+=step
                else:continue
                assert (3*c*((u+6*s)//p)-s*K-a*E)%(2*a*E)==0
                step*=E
                while u<1000000:u+=step
                yield dict(a=a,K=K,E=E,c=c,q=q,p=p,u=u,step=step,R=R)


def legal(seed,d,j,clean):
    a,E,q,p,u,step,R=(seed[z] for z in ('a','E','q','p','u','step','R'))
    u+=step*j
    s=increasing(a)
    if d in SMALL and (clean or d<=31) and any(x%d==0 for x in arms(u,a)):return False
    if d==3:return True
    for v,z,t in ((u,q,-11*s),(u+6*s,p,7*s)):
        contact=hit(a,t,R,d,(v//z)%(2*a*d),z)
        if d<E and contact:return False
        if d==E and any(abs(k)<=gcd(a*E,3*b) for b,k in contact):return False
    return True


SMALL=set(primes(90))


def solve(seed,clean=True):
    # Combine periodic constraints with generalized CRT. A level d only sees j mod d.
    E=seed['E']
    constraints=[]
    for d in chain([E],range(E-1,1,-1)):
        period=d//gcd(d,3*E)
        B=[j for j in range(period) if legal(seed,d,j,clean)]
        if not B:return None,('empty',d)
        if len(B)<period:constraints.append((period,B,d))

    def search(x,M,todo):
        if not todo:return x,M
        rank=[]
        for d,B,h in todo:
            g=gcd(M,d)
            good=[j for j in B if (j-x)%g==0]
            if not good:return None
            if len(good)<d//g:
                rank.append((len(good),d,h,good))
        if not rank:return x,M
        _,d,h,good=min(rank)
        todo=[r for r in todo if r[2]!=h]
        g=gcd(M,d)
        v=pow(M//g,-1,d//g)
        for j in good:
            answer=search(x+M*((j-x)//g*v%(d//g)),M*d//g,todo)
            if answer is not None:return answer
        return None

    sol=search(0,1,constraints)
    return (sol,('ok',E)) if sol else (None,('joint',E))


def classify():
    cases=[]
    counts={}
    for a in (1,2):
        for K in range(2,3*(a+3)):
            freq=Counter()
            for seed in seeds(a,K,lo=32):
                sol,cause=solve(seed)
                freq[cause[0]]+=1
                if not sol:continue
                j,period=sol
                # Erase possible outside competitors while keeping the modular solution.
                ps=[p for p in primes(21*seed['E']) if p not in [seed['q'],seed['p']]]
                for shift in range(1000):
                    u=seed['u']+seed['step']*(j+period*shift)
                    sites=arms(u,a)
                    if all(all(x%p for x in sites) for p in ps):break
                else:raise ArithmeticError('use CRT instead of scanning the first thousand lifts')
                N=3*sites[0]+11
                cases.append(dict(seed=seed,j=str(j),period=str(period),shift=shift,N=str(N)))
            if freq:counts[f'{a}/{K}']=dict(freq)
    return dict(counts=counts,cases=cases)


if __name__=='__main__':
    result=classify()
    print(result['counts'])
    print(result['cases'][-1])
