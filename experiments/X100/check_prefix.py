"""X100 C. Exact prefix compression; small fixtures, not the asymptotic extractor."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, lcm
from functools import lru_cache
import json
import random

from check_smooth import count_witnesses,eligible,factors


def dependence(cols):
    """Incremental integer elimination with integer null certificate."""
    pivots = {}
    for i,col in enumerate(cols):
        row = list(col) + [int(h==i) for h in range(len(cols))]
        for j in range(len(col)):
            if row[j] == 0:
                continue
            if j not in pivots:
                pivots[j] = row
                break
            old = pivots[j]
            den, num = old[j], row[j]
            row = [a*den-b*num for a,b in zip(row,old)]
            d = gcd(*row)
            if d>1:
                row = [q//d for q in row]
        else:
            delta = row[len(col):]
            assert min(delta)<0<max(delta)
            assert not any(sum(t*x for t,x in zip(delta,z)) for z in zip(*cols))
            return delta


def compress(bits, count, guard=True):
    target = count(0,0)
    weights = {0:Q(1)}
    trace = []
    for h in range(1,bits+1):
        weights = {2*x+k:a/2 for x,a in weights.items() for k in (0,1)}
        table = {x:count(h,x) for x in weights}
        before = len(weights)
        while True:
            ids = list(weights)
            cols = [(1,)+table[x] for x in ids]
            rel = dependence(cols)
            if rel is None:
                break
            step = min(weights[x]/d for x,d in zip(ids,rel) if d>0)
            weights = {x:a for x,d in zip(ids,rel) if (a:=weights[x]-step*d)>0}
        assert len(weights) <= len(target)+1
        if guard:
            assert sum(weights.values()) == 1
            for j,c in enumerate(target):
                assert sum(a*table[x][j] for x,a in weights.items()) * (1<<h) == c
        trace.append([h,before,len(weights),lcm(*(w.denominator for w in weights))])
    return weights,trace


def fixture(N,m,ell,B,marks,root,held):
    # The two small cubic families only mimic the arithmetic tests, not the rank theorem.
    allowed = tuple(p for p in range(2,B+1) if factors(p)==(p,) and p*p>B)
    witness = count_witnesses(21,3,allowed,True)
    def decode(v):
        return ((v>>2)-4,(v&3)-2)
    def f(i,a,z):
        x,y = decode(z)
        return (a-m)*(a*a+(2*i+1)*a+4+ell*(x+y*a))+(2*i+1)*N
    def der(i,a,z):
        x,y = decode(z)
        return a*a+(2*i+1)*a+4+ell*(x+y*a)+(a-m)*(2*a+2*i+1+ell*y)
    p,r = root
    pairs = list(combinations(marks,2))
    @lru_cache(maxsize=None)
    def vector(w,network):
        v = (w>>5,w&31)
        def ok(n):
            assert n < (1<<21)
            return witness[n] if network else int(eligible(n,allowed))
        def smooth(a):
            return ok(abs(f(0,a,v[0])))*ok(abs(f(1,a,v[1])))
        arows = {a:smooth(a) for a in marks}
        R = [int(f(i,r,v[i])%p == 0) for i in range(2)]
        D = [int(der(i,r,v[i])%p == 0) for i in range(2)]
        H = [int(f(i,r+1,v[i])%p == 0) for i in range(2)]
        one = [arows[a] for a in marks]
        two = [arows[a]*arows[b] for a,b in pairs]
        rows = R+[R[0]*R[1],R[0]*D[0],R[1]*D[1],R[0]*H[0]]
        gate = [q*R[0] for q in one+two]
        return tuple(one+two+rows+gate)
    bits = 10
    @lru_cache(maxsize=None)
    def counts(h,x):
        # Exact reference implementation on the unsummed suffix.
        rows = [vector(w,True) for w in range(x<<(bits-h),(x+1)<<(bits-h))]
        return tuple(map(sum,zip(*rows)))
    direct = [vector(w,False) for w in range(1<<bits)]
    assert all(v==vector(i,True) for i,v in enumerate(direct))
    target = tuple(map(sum,zip(*direct)))
    assert counts(0,0)==target
    weights,trace=compress(bits,counts)
    assert all(sum(t*direct[x][j] for x,t in weights.items())==Q(n,1<<bits)
               for j,n in enumerate(target))
    # Select coefficients after the support has been fixed.
    rng = random.Random(100+N)
    for _ in range(50):
        coeffs=[rng.randrange(-100,101) for _ in target]
        mean = Q(sum(a*c for a,c in zip(coeffs,target)),1<<bits)
        leaf = lambda x: sum(a*c for a,c in zip(coeffs,direct[x]))
        assert sum(t*leaf(x) for x,t in weights.items())==mean
        assert min(leaf(x) for x in weights)<=mean
    # A diagnostic with a test intentionally left out of the compression.
    n = sum(eligible(abs(f(0,held,w>>5)),allowed) and
            eligible(abs(f(1,held,w&31)),allowed) for w in range(1<<bits))
    approx = sum(a for w,a in weights.items() if eligible(abs(f(0,held,w>>5)),allowed)
                 and eligible(abs(f(1,held,w&31)),allowed))
    # A joint event after preserving just the marginals.
    @lru_cache(maxsize=None)
    def only_one(h,x):
        return counts(h,x)[:len(marks)]
    loose,_ = compress(bits,only_one)
    lost = []
    for i,pair in enumerate(pairs,len(marks)):
        u = Q(target[i],1<<bits)
        v = sum(t*direct[x][i] for x,t in loose.items())
        if u!=v:
            lost.append([*pair,str(u),str(v)])
    return dict(N=N,m=m,B=B,ell=ell,marks=marks,root=root,K=len(target),
                nonzero=sum(v>0 for v in target),support=len(weights),trace=trace,
                weights=[[w,str(t)] for w,t in sorted(weights.items())],
                joint_errors_if_only_marginals=lost,
                control=[held,str(Q(n,1<<bits)),str(approx)],columns=target,
                block_counts=counts.cache_info().misses,late_scores=50)


def split(n,b,e):
    if e<=0 or pow(b,e,n)!=1:
        return None
    k = (e & -e).bit_length()-1
    x = pow(b,e>>k,n)
    for _ in range(k+1):
        g = gcd(x-1,n)
        if 1<g<n:
            return g
        x = x*x%n


def local_orders():
    # Test only the local-order implication. Orders here are supplied by direct enumeration.
    primes = [p for p in range(3,101) if factors(p)==(p,)]
    records={}
    for i,(p,q) in enumerate(combinations(primes,2)):
        p,q=sorted((p,q),key=lambda v:(v-1)&-(v-1),reverse=True)
        eq = ((p-1)&-(p-1))==((q-1)&-(q-1))
        def symbol(b,p):
            return 1 if pow(b,(p-1)//2,p)==1 else -1
        for e,f in [(1,1),(2,1),(1,3)]:
            n=p**e*q**f
            for b in [2,3,5,7,11,13,17]:
                if n % b==0:
                    continue
                if symbol(b,p)*(symbol(b,q) if eq else 1)!=-1:
                    continue
                def ordp(p):
                    return next(r for r in range(1,p) if pow(b,r,p)==1)
                E = lcm(ordp(p)*p**(e-1),ordp(q)*q**(f-1))*(1+i%6)
                g=split(n,b,E)
                assert g is not None and n%g==0 and 1<g<n
                key = ('equal' if eq else 'unequal')+('_power' if e+f>2 else '')
                records[key]=records.get(key,0)+1
    assert split(77,2,3) is None
    return records


def check():
    rows=[fixture(323,7,11,61,(2,3,11,14,17),(13,1),5),
          fixture(437,8,13,103,(1,3,4,10,13,15),(17,4),7),
          fixture(1073,11,7,103,(1,4,6,9,12,13),(17,2),15)]
    assert all(r['joint_errors_if_only_marginals'] for r in rows)
    assert all(r['control'][1]!=r['control'][2] for r in rows)
    return dict(compression=rows,sign_and_power=local_orders())


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True,indent=2))
