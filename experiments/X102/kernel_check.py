"""Finite arithmetic checks for KERNEL, SELBERG and PAIRS.

This code checks identities and contrasts, not hypothesis (K).  The small
integer parameters are chosen for replay, not by extrapolating the exponents.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, gcd, lcm, log, prod
from pathlib import Path
import json


def interval(x, err, digits=22):
    scale=10**digits
    def down(y):
        return y.numerator*scale//y.denominator
    def display(v):
        return '%d.%0*d' % (v//scale,digits,v%scale)
    return [display(down(x)), display(-down(-x-err))]


def constant(kmin, kmax=11, degree=94):
    # [x^n](sum (i!)^2 x^i)^k. Group (2) by n=sum m_i.
    coefficients=[1]+[0]*degree
    facts=[factorial(n) for n in range(degree+kmax+1)]
    total=Q(0)
    tail=Q(0)
    for k in range(1,kmax+1):
        coefficients=[sum(coefficients[n-i]*facts[i]**2 for i in range(n+1))
                      for n in range(degree+1)]
        if k < kmin:
            continue
        for n in range(degree+1):
            total += Q(coefficients[n], (2**(k+n))*(facts[k]*facts[n+k-1])**2)
        n=degree+1
        first=Q(facts[n+k-1],facts[n]*facts[k-1]*2**(k+n))
        ratio=Q(n+k,2*(n+1))
        tail+=first/(1-ratio)/(facts[k]*facts[k-1])**2
    k=kmax+1
    tail+=Q(1,(facts[k]*facts[k-1])**2)/(1-Q(1,(k*(k+1))**2))
    return {'interval':interval(total,tail),'tail_lt':float(tail)*1.00001,
            'max_total_degree':degree,'max_k':kmax}


def rational_features():
    t=tuple(Q(i,24) for i in (2,5,8,9))
    s=tuple(Q(i,36) for i in (3,6,12,15))
    k=len(t)
    r=4
    def tensor(v,m):
        return sum(prod(v[j]**(m[i]+1) for i,j in enumerate(p))
                   for p in permutations(range(k)))/factorial(k)
    expanded=sum(tensor(t,m)*tensor(s,m)/2**(k+sum(m))
                 for m in product(range(r+1),repeat=k))
    truncated=Q(0)
    entire=Q(0)
    for p in permutations(range(k)):
        products=[t[i]*s[j]/2 for i,j in enumerate(p)]
        truncated+=prod(q*(1-q**(r+1))/(1-q) for q in products)/factorial(k)
        entire+=prod(q/(1-q) for q in products)/factorial(k)
    assert expanded==truncated and 0 < expanded < entire
    return {'per_coordinate_cap':r, 'features':(r+1)**k,
            'exact':str(expanded),'closed':str(entire),
            'synthetic_t':[str(v) for v in t],'synthetic_s':[str(v) for v in s]}


@lru_cache(None)
def factors(n):
    ans=[]
    p=2
    while p*p<=n:
        while n%p==0:
            ans.append(p)
            n//=p
        p=3 if p==2 else p+2
    if n>1:
        ans.append(n)
    return tuple(ans)


def phi(n):
    return prod(p-1 for p in set(factors(n)))*n//prod(set(factors(n)))


def mu(n):
    f=factors(n)
    return 0 if len(f)!=len(set(f)) else (-1)**len(f)


def configure(n,b0,rows):
    global N, D, z, slopes, base, rho, primes, divisors, C, lambdas, W, full_period
    N=n
    D=z=11
    slopes=rows
    base=b0
    rho=Q(phi(N),N)
    primes=[p for p in range(2,z+1) if factors(p)==(p,) and N%p]
    divisors=[d for d in range(1,D+1) if gcd(d,N)==1 and mu(d)!=0]
    C=sum(Q(1,phi(d)) for d in divisors)
    lambdas={d:d*sum(mu(r//d)*mu(r)*Q(1,phi(r))/C
                        for r in divisors if r%d==0) for d in divisors}
    W=prod(Q(p,p-1) for p in primes)
    full_period=prod(set(factors(N)).union(primes))
    sieve.cache_clear()
    assert all(min(factors(a))>D and gcd(a,N)==1 for a in slopes)


@lru_cache(None)
def sieve(b):
    return sum(w for d,w in lambdas.items() if b%d==0)**2


def w(y):
    return W if all(y%p!=0 for p in primes) else Q(0)


def local_check(a,ap):
    h=ap-a
    def f(d):
        return prod(Q(1,p-2+(h%p==0)) for p in set(factors(d)))
    shape=prod(Q(p,p-1)**2*(1-Q(2-(h%p==0),p)) for p in primes)
    diagonal=sum(lambdas[d]*lambdas[e]/lcm(d,e) for d in divisors for e in divisors)
    assert diagonal==1/C
    deformed=sum(lambdas[d]*lambdas[e]*f(lcm(d,e)) for d in divisors for e in divisors)
    gram=Q(0)
    for r in divisors:
        assert sum(lambdas[d]/d for d in divisors if d%r==0)==Q(mu(r),phi(r))/C
        yp=sum(lambdas[d]*f(d) for d in divisors if d%r==0)
        gram+=prod(1/f(p)-1 for p in factors(r))*yp**2
    unweighted=sum(w(N-a*b)*w(N-ap*b)
                   for b in range(full_period) if gcd(b,N)==1)/full_period
    empirical=sum(sieve(b)*w(N-a*b)*w(N-ap*b)
                  for b in range(full_period) if gcd(b,N)==1)/full_period
    assert deformed==gram
    assert unweighted==rho*shape
    assert empirical==rho*shape*deformed
    return {'period':full_period, 'unweighted':str(unweighted),
            'weighted':str(empirical), 'Q':str(deformed),'diagonal':str(diagonal)}


@lru_cache(None)
def shape(y):
    f=factors(y)
    if len(f)<4 or len(set(f))<len(f):
        return ()
    return tuple(log(p)/log(y) for p in f)


def kernel(y,yp):
    t=shape(y)
    s=shape(yp)
    k=len(t)
    if k<4 or len(s)!=k:
        return 0.
    return prod(t)*prod(s)/(2**k*factorial(k))*sum(
        prod(1/(1-t[i]*v/2) for i,v in enumerate(permutation))
        for permutation in permutations(s))


features=((0,0,0,0),(1,0,0,0),(0,2,0,0),(0,0,0,0,0))


def feature(y,m):
    t=shape(y)
    if len(t)!=len(m):
        return 0.
    return sum(prod(v**(1+m[i]) for i,v in enumerate(p))
               for p in permutations(t))/factorial(len(m))


def true_rows(a,ap,retain_residues=False):
    bins=defaultdict(list)
    for b in range(base,2*base):
        if gcd(N,b)!=1:
            continue
        y=N-a*b
        yp=N-ap*b
        if not (N<=3*y<=2*N and N<=3*yp<=2*N):
            continue
        bins[(sieve(b),w(y),w(yp),b%full_period if retain_residues else 0)].append((b,y,yp))
    actual=rotated=0.
    hits=other=count=0
    baseline=Q(0)
    for (weight,wy,wyp,residue),rows in bins.items():
        count+=len(rows)
        baseline+=len(rows)*weight*wy*wyp
        for i,(b,y,yp) in enumerate(rows):
            replacement=rows[(i+1)%len(rows)][2]
            assert a*b+y==ap*b+yp==N
            assert ap*y-a*yp==(ap-a)*N
            assert w(yp)==w(replacement)
            if retain_residues:
                assert (yp-replacement)%full_period==0
            value=kernel(y,yp)
            changed=kernel(y,replacement)
            if value>0:
                assert sum(2**(-len(m)-sum(m))*feature(y,m)*feature(yp,m)
                           for m in features)<=value*(1+1e-12)
                hits+=1
            if changed>0:
                other+=1
            actual+=float(weight*rho**2)*log(y)*log(yp)*value
            rotated+=float(weight*rho**2)*log(y)*log(replacement)*changed
    return {'pair':[a,ap],'rows':count,'groups':len(bins),'Q_circle':str(baseline),
            'true_nonzero':hits,'rotated_nonzero':other,
            'Q_K':actual,'Q_K_rotated':rotated, 'local':local_check(a,ap)}


def case(n,b0,rows):
    configure(n,b0,rows)
    result={'N':N,'D':D,'z':z,'a':slopes,'B':base,
            'lambdas':{str(d):str(w) for d,w in lambdas.items()},
            'pairs':[true_rows(a,b) for a,b in combinations(slopes,2)],
            'residue_preserving':[true_rows(a,b,True) for a,b in combinations(slopes,2)]}
    assert any(abs(row['Q_K']-row['Q_K_rotated'])>1e-16 for row in result['pairs'])
    for ordinary,fine in zip(result['pairs'],result['residue_preserving']):
        assert ordinary['Q_circle']==fine['Q_circle']
        assert abs(ordinary['Q_K']-fine['Q_K'])<1e-15
    assert any(abs(row['Q_K']-row['Q_K_rotated'])>1e-16 for row in result['residue_preserving'])
    return result


def main():
    result={'constant_3':constant(3),'constant_4':constant(4),
            'rational':rational_features(),
            'cases':[case(2**20,8192,(37,41,43,47)),
                     case(3*2**22,32768,(221,223))]}
    text=json.dumps(result,sort_keys=True,indent=2)+'\n'
    Path(__file__).with_suffix('.json').write_text(text)
    print(text,end="")


if __name__=='__main__':
    main()
