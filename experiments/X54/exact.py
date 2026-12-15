"""X54. Integer whole-window transform. Tests use short schedules, see EXAMPLES."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import comb, prod, isqrt
import json

from cost import zeta, invert


def mask(h, s):
    return comb(s-1,2*(h+2)) if s else 1


def table(X,B,J):
    # T_j=X^(1/2^j), Y_j=T_j^(1/B). All comparisons use integer powers.
    assert X>32 and B>=2 and J>0
    prime = bytearray([1])*(X+1)
    prime[0]=prime[1]=0
    factors=[[] for _ in range(X+1)]
    mu=[1]*(X+1)
    for p in range(2,X+1):
        if prime[p]:
            for d in range(p,X+1,p):
                factors[d].append(p)
                mu[d] *= -1
                if d!=p:
                    prime[d]=0
            for d in range(p*p,X+1,p*p):
                mu[d]=0
    powers = [2**k for k in range(J+1)]
    T = [X]
    while len(T)<=J:
        a=T[-1]
        T.append(isqrt(a))
    Y = []
    for t in T:
        a=1
        while (a+1)**B<=t:
            a+=1
        Y.append(a)
    # Tail segments of the mask after the stop remain part of its definition.
    while Y[-1]>=2:
        Y.append(isqrt(Y[-1]))
    V = zeta(X,{t*t:mu[t] for t in range(1,Y[J]+1)})

    def divisors(n):
        out = [1]
        for p in factors[n]:
            part = out[:]
            d=p
            while n%d==0:
                out.extend(v*d for v in part)
                d*=p
        return out

    @lru_cache(maxsize=None)
    def gamma(n,u):
        if n==1:
            return 1
        if u>=n:
            return mu[n]
        if factors[n][-1]>u:
            return 0
        return -sum(gamma(n//d,min(n//d,u)) for d in divisors(n) if 1<d<=u)

    @lru_cache(maxsize=None)
    def A(d,j):
        u,v=powers[j],powers[j+1]
        if X**(u-1)<=d**u and X**(v-1)>d**v:
            return gamma(d,min(T[j],(X-1)//d))
        return 0

    @lru_cache(maxsize=None)
    def G(d,j,p):
        v=powers[j+1]
        if d**v<X**(v-1)<=(d*p)**v:
            return -gamma(d,T[j+1])
        return 0

    # Compute the entire sequence before looking at any candidate table.
    g = [0]*(X+1)
    skip = [0]*(X+1)
    checks=Counter()
    layers=[Counter() for _ in powers[:-1]]
    for x in range(1,X+1):
        if not V[x]:
            continue
        direct = x>X//2 and bool(mu[x])
        ds = divisors(x)
        block = [[p for p in factors[x] if lo<p<=hi] for hi,lo in zip(Y,Y[1:])]
        rc = list(map(len,block))

        def H(bound):
            # Evaluate by marking the largest prime. Used only for squarefree x>1.
            p=factors[x][-1]
            return sum(gamma(d,bound) for d in ds if x%(p*d)==0 and x//d<=bound)

        for j in range(J):
            t,r=T[j:j+2]
            w=prod(mask(i-j,rc[i]) for i in range(j,len(rc)))
            nxt=prod(mask(i-j-1,rc[i]) for i in range(j+1,len(rc)))
            a=w*sum(A(d,j) for d in ds)
            b=0
            b_true=0
            for i in range(j,len(rc)):
                if not rc[i]:
                    continue
                h=i-j
                # Replace the early segments first. D_h is the difference on i.
                rest=prod(mask(k-j-1,rc[k]) for k in range(j+1,i))
                rest*=prod(mask(k-j,rc[k]) for k in range(i+1,len(rc)))
                if not rest:
                    continue
                upper=2*(h+2)
                s1=s2=0
                for order,p in enumerate(block[i]):
                    # p is the least selected prime of the changing segment.
                    c=sum((-1)**k*comb(rc[i]-1-order,k-1)
                          for k in range(1 if h==0 else upper-1,upper+1))
                    if not c:
                        continue
                    ds0=[d for d in ds if x%(d*p)==0]
                    s1+=c*sum(G(d,j,p) for d in ds0)
                    if direct:
                        s2-=c*sum(gamma(d,r) for d in ds0 if x//(p*d)<=r<x//d)
                b+=rest*s1
                b_true+=rest*s2
            g[x] += a+b
            skip[x] += a
            if direct:
                h0,h1=H(t),H(r)
                assert b_true==(w-nxt)*h1
                s=sum(gamma(d,min(t,x//d-1)) for d in ds if r<x//d<=t)
                assert s==h0-h1
                if a!=w*s or b!=b_true:
                    assert factors[x][-1]<=t
                    edge=any(q<=r<2*q or (j>0 and q<=t<2*q) for q in ds)
                    near=any(2*q>r and q<=t and any(q<=m<2*q and m<=t and
                             x%(q*m)==0 for m in ds) for q in ds)
                    assert (b==b_true or edge) and (a==w*s or edge or near)
                    layers[j]['endpoint_or_tie']+=1
                layers[j]['differentiated']+=int(b_true!=0)
                layers[j]['derivative_output']+=int(b!=0)
                layers[j]['derivative_error']+=int(b!=b_true)
                layers[j]['fixed_derivative']+=int(a!=w*h0-nxt*h1 and a+b==w*h0-nxt*h1)
            elif x>X//2:
                assert any(t*t<=x and x%(t*t)==0 and t>Y[J] for t in range(2,1+isqrt(x)))
        g[x]*=V[x]
        skip[x]*=V[x]
        if direct:
            checks['squarefree']+=1
            checks['terminal']+=int(H(T[J])!=0)
            if prime[x]:
                assert g[x]==1
            if g[x]!=prime[x] and factors[x][-1]>T[J]:
                assert any(any(q<=t<2*q for t in T[1:]) or
                           any(q<=m<2*q and x%(m*q)==0 for m in ds)
                           for q in ds)
    coeff = invert(X,g,0)
    assert zeta(X,coeff)==g
    for d,w in list(coeff.items()):
        if d>X//2 and w:
            checks['high_in_finite']+=1
    return prime,coeff,g,skip,dict(X=X,B=B,J=J,T=T,Y=Y,checks=dict(checks),
                                    layers=list(map(dict,layers)),support=len(coeff))


def probe(data,X,N,keep=False):
    prime,base,g,skip,log=data
    rows=[x for x in range(X//2+1,X+1) if X//2<N-x<=X and prime[N-x]]
    fixed=dict(base)
    corrections=[]
    for x in rows:
        if not prime[x] and g[x]:
            fixed[x]=fixed.get(x,0)-g[x]
            corrections.append([x,-g[x]])
    # Collect identical columns, with their full integer coefficients.
    query={}
    cols=set(rows)
    unmerged=0
    for d,w in sorted(fixed.items()):
        if not w:
            continue
        col=tuple(x for x in range(d,X+1,d) if x in cols)
        if col:
            unmerged+=1
            query.setdefault(col,[d,0])[1]+=w
    pairs=sorted([d,w] for d,w in query.values() if w)
    recovered=zeta(X,dict(pairs))
    assert all(recovered[x]==int(prime[x]) for x in rows)
    # Subtables where both scans have exactly the same mod-3 and mod-5 masks.
    buckets=[[x for x in rows if x%15==j] for j in range(15)]
    e=[x for z in buckets for x in z[::2]]
    f=[x for z in buckets for x in z[1::2]+z[:len(z)%2]]
    def test(v):
        s=set(v)
        assert len(v)==len(s)
        counts=[sum(1 for x in range(d,X+1,d) if x in s) for d,w in pairs]
        res=sum(w*a for (d,w),a in zip(pairs,counts))
        assert res==sum(prime[x] for x in s)
        return [[sum(x%d==0 for x in s) for d in range(1,6)],res]
    a,b=test(e),test(f)
    assert a[0]==b[0]
    out=dict(N=N,rows=len(rows),direct=sum(prime[x] for x in rows),
             nonprime_errors=len(corrections),abs_error=sum(abs(w) for x,w in corrections),
             max_abs=max([abs(w) for x,w in corrections]+[0]),
             without_derivative=sum(skip[x]!=int(prime[x]) for x in rows),
             unmerged=unmerged,paid=len(pairs),paired=[a,b],
             first=corrections[:4],sha=sha256(json.dumps(pairs).encode()).hexdigest())
    if keep:
        out['query']=pairs
    return out


def main():
    out=[]
    for X,B,J,tests in [(1600,2,2,[2566]),(100000,4,2,[159236,150150]),
                        (100000,6,1,[159236,150150]),(131072,3,2,[196608]),
                        (222222,5,2,[362000])]:
        data=table(X,B,J)
        result=data[-1]
        result['windows']=[probe(data,X,N,X==1600) for N in tests]
        out.append(result)
    return dict(holdout=[131072,222222],cases=out)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
