"""Physical product groups of sizes 1, 2^2 and 2^3. No primality oracle or input file."""
from functools import lru_cache
from itertools import combinations
from math import isqrt,prod,gcd
import json

def cbrt(n):
    a=1
    while a**3<=n:a*=2
    lo=a//2
    while lo+1<a:
        t=(a+lo)//2
        if t**3<=n:lo=t
        else:a=t
    return lo

def ps(n):
    sieve=bytearray(b'\1')*(n+1)
    sieve[:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if sieve[i]:sieve[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if sieve[i]]

def solve(X,N,U,low):
    P=ps(isqrt(X))
    @lru_cache(maxsize=None)
    def prime(n):
        assert n<=X
        if n<=1:return False
        for p in P:
            if p*p>n:break
            if n%p==0:return False
        return True
    root=prod(low)
    assert gcd(N,root)==1 and U**2>X
    lo=N-X
    chosen=set()
    report=[]
    def supply(d,count):
        out=[]
        for q in range((lo+d-1)//d,X//d+1):
            if q>U and prime(q) and prime(N-q*d) and q*d not in chosen:
                out.append(q)
                if len(out)==count:return out
        return []
    def rows(m):
        a0=cbrt(N//(2*m))
        candidates=[p for p in range(max(root+1,82*a0//100),118*a0//100+1) if prime(p)]
        for a,b,c in combinations(candidates,3):
            if a*b<=U or m*c*2*U>=X:continue
            x=m*a*b*c
            if x<lo or x>X or x in chosen or not prime(N-x):continue
            pool=[supply(d,n) for d,n in [(m,2),(m*a,1),(m*b,1),(m*c,1)]]
            if all(pool):
                q1,q2=pool[0];u,v,t=[r[0] for r in pool[1:]]
                return [(1,[a,b,c]),(1,[q1]),(1,[q2]),(-1,[a,u]),(-1,[b,v]),(-1,[c,t])]
        raise ValueError(('missing',m))
    for k in range(len(low)+1):
        for S in combinations(low,k):
            m=prod(S)
            for w,fs in rows(m):
                f=sorted([*S,*fs])
                x=prod(f)
                assert lo<=x<=X and x not in chosen and X<2*(N-x)<=2*X
                assert all(prime(v) for v in f) and len(f)==len(set(f)) and prime(N-x)
                assert all(2*U*prod(H)<X or prod(H)>U for j in range(len(f)+1) for H in combinations(f,j))
                chosen.add(x)
                report.append(dict(x=x,p=N-x,sign=w,m=m,factors=f,mu=(-1)**len(f)))
    assert sum(r['sign'] for r in report if prime(r['x']))==2
    for d in range(1,U+1):
        cls=N%d
        assert sum(r['sign'] for r in report if r['p']%d==cls)==0
    visible=[]
    for d in range(1,root+1):
        rows_d=[r for r in report if r['p']%d==N%d]
        val=sum(r['sign']*r['mu'] for r in rows_d)
        if rows_d:visible.append([d,len(rows_d),val])
        assert val==(0 if d<root else -6*(-1)**len(low))
    return dict(X=X,N=N,U=U,small_primes=low,first_twist_difference=root,verified_A_through=U,
                deltaG=2,changed=len(chosen),visible_schema=['d','active','twist'],visible=visible,rows=report)

if __name__=='__main__':
    X=10**11
    N=next(n for n in range(8*X//5,8*X//5+100,2) if gcd(n,105)==1)
    cases=[(335000,[3,5]),(335000,[3,5,7]),(1250000,[3,5])]
    print(json.dumps([solve(X,N,U,small) for U,small in cases],indent=2))
