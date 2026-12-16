"""Unit-mass counterfactuals for Lemma D. All integers and factors stay put."""
from collections import Counter,defaultdict
from hashlib import sha256
from math import isqrt
from random import Random
import json
from ap import primes


def products(B,X):
    ps=primes(B)
    def rec(n,j):
        yield n
        for i in range(j,len(ps)):
            p=ps[i]
            if p*n>X:break
            yield from rec(n*p,i+1)
    return rec(1,0)


def audit(B,logq,k,rng):
    q=1<<logq
    M=1<<(logq//k)
    X=q*M
    assert q>B and M**k<=q
    counts=Counter(n%(2*q) for n in products(B,X) if n>q)
    a=max(range(1,q,2),key=lambda t:(min(counts[t],counts[t+q]),counts[t]+counts[t+q],-t))
    x,y=counts[a],counts[a+q]
    assert min(x,y)>0
    lo,hi=(a,a+q) if x<=y else (a+q,a)
    branch={lo:[],hi:[]}
    for n in products(B,X):
        if n>q and n%q==a:branch[n%(2*q)].append(n)
    first=sorted(branch[lo])
    second=sorted(branch[hi])[:len(first)]
    delta=dict([(n,-1) for n in first]+[(n,1) for n in second])
    assert not sum(delta.values()) and all(n%q==a and n>q for n in delta)
    after=[counts[t]+sum(delta.get(n,0) for n in branch[t]) for t in [a,a+q]]
    assert min(after)==0 and max(after)==x+y
    # The worst majorant for arbitrary test f is attained by |delta|.
    checked=0
    worst_n=0
    worst_d=1
    worst=None
    tests=[(1,X,r) for r in [1,2,3,q-1,q,2*q,q+1,5*q,17*q,27*q,X,X+1]]
    for j in range(220):
        l=rng.randrange(1,X+1)
        h=rng.randrange(l,X+1)
        r=rng.randrange(1,X+1) if j%2 else rng.choice(range(1,23))*(q>>rng.randrange(logq+1))
        tests.append((l,h,r))
    for l,h,r in tests:
        mass=Counter(n%r for n in delta if l<=n<=h)
        Y=h-l+1
        for i in range(1,k+1):
            num=sum(u**(2*i) for u in mass.values())*r**(i-1)
            den=(r+Y)**i
            assert num<=2**(2*i)*den
            if i==k and num*worst_d>worst_n*den:
                worst_n,worst_d,worst=num,den,[l,h,r]
            checked+=1
    return dict(B=B,q=q,M=M,k=k,X=X,a=a,initial=[x,y],after=after,
                moves=len(first),first=[first[0],second[0]],
                exact_parent=sum(delta.values()),power_bounds=checked,
                excess_max=[worst_n,worst_d,worst],
                signature=sha256(str(sorted(delta.items())).encode()).hexdigest()[:20])


if __name__=='__main__':
    rng=Random(97241)
    specs=[(256,12,2),(1024,16,2),(128,18,3)]
    print(json.dumps([audit(*s,rng) for s in specs],sort_keys=True,indent=1))
