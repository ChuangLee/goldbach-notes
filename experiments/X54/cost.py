"""X54 whole-window linear certificates. Run from this directory with Python 3.9+."""
from collections import Counter, defaultdict
from math import comb, isqrt
from hashlib import sha256
import json


def coefficients(X, K):
    # Enumerate the non-unit factors in nondecreasing order.
    # Reinsert their positions, including unit slots, with exact multiplicity.
    beta = [Counter() for _ in range(K+1)]

    def visit(d, m, r, same, perm):
        for j in range(r+1, K+1):
            beta[j][d] += perm*comb(j-1,r)
        if r == K-1:
            return
        for a in range(m, 1+isqrt((X-1)//d)):
            t = same+1 if a == m else 1
            assert (perm*(r+1)) % t == 0
            visit(d*a, a, r+1, t, perm*(r+1)//t)
    visit(1, 2, 0, 0, 1)
    return beta


def zeta(X, coefficients):
    result = [0]*(X+1)
    for d,w in coefficients.items():
        for n in range(d, X+1, d):
            result[n] += w
    return result


def invert(X, values, mod):
    result = {}
    a = values[:]
    for d in range(1,X+1):
        w = a[d] % mod if mod else a[d]
        if w:
            result[d] = w
            for n in range(2*d, X+1, d):
                a[n] -= w
    return result


def masks(X, Y):
    prime, mu = [True]*(X+1), [1]*(X+1)
    prime[:2] = [False]*2
    small = []
    omega = [0]*(X+1)
    for p in range(2,X+1):
        if not prime[p]:
            continue
        if p <= Y:
            small.append(p)
        for d in range(p, X+1, p):
            omega[d] += 1
            mu[d] *= -1
            if d > p:
                prime[d] = False
        for d in range(p*p, X+1, p*p):
            mu[d] = 0
    V = zeta(X,{t*t:mu[t] for t in range(1,Y+1)})
    W = [1]*(X+1)
    blocks = {}
    for p in small:
        i = 0
        while p**(2**(i+1)) <= Y:
            i += 1
        blocks.setdefault(i,[]).append(p)
    for i, primes in blocks.items():
        a = [0]*(X+1)
        for p in primes:
            for d in range(p, X+1, p):
                a[d] += 1
        for n,r in enumerate(a):
            if r:
                W[n] *= comb(r-1, 2*(i+2))
    return prime, mu, W, V, omega


def setup(X,Y,K):
    beta = coefficients(X,K)
    p, mu, W, V, omega = masks(X,Y)
    b = [zeta(X,r) for r in beta]
    # Inspect all discrepancies before row correction, including even integers.
    near = [K+1]*(X+1)
    for a in range(1, isqrt(X)+1):
        for u in range(a,min(2*a,X//a+1)):
            j = 1
            while j <= K and (2*a)**j < X:
                j += 1
            for x in range(a*u, X+1, a*u):
                near[x] = min(j,near[x])
    for x in range(X//2+1,X+1):
        if mu[x]:
            for j in range(1,K+1):
                ideal = j**(omega[x]-1)
                assert b[j][x] >= ideal
                assert b[j][x] == ideal or near[x] <= j
    return p, mu, W, V, omega, b, near


def audit(X,N,Y,K,mod,data,keep):
    p, mu, W, V, omega, b, near = data
    rows = [x for x in range(X//2+1,X+1) if X//2 < N-x <= X and p[N-x]]
    truth = [int(p[x]) for x in rows]
    def red(n):
        return n % mod if mod else n
    wt = {mod:1} if mod else {j:(-1)**(j-1)*comb(K,j) for j in range(1,K+1)}
    pure = [sum(w*b[j][n] for j,w in wt.items()) for n in range(X+1)]
    main = [red(t*w*v) for t,w,v in zip(pure,W,V)]
    coeff = invert(X,main,mod)
    assert all(d**K <= X**(K-1)*Y**(14*K) for d in coeff)
    pre = zeta(X,coeff)
    assert all(red(pre[x])==main[x] for x in range(1,X+1))
    bad = Counter()
    first = {}
    for x,t in zip(rows,truth):
        if main[x] == t:
            continue
        assert W[x] and not t
        if not mu[x]:
            label = 'square'
            assert any(x % (r*r)==0 for r in range(Y+1,isqrt(x)+1))
        elif not mod and omega[x]>K:
            label = 'many'
        else:
            assert near[x]<=K
            label = 'boundary'
        bad[label] += 1
        first.setdefault(label,[x,N-x,main[x]])
        coeff[x] = red(coeff.get(x,0)+t-main[x])
    # Same incidence vector is paid for only once. The table depends on (X,N), never on E.
    ids = {x:i for i,x in enumerate(rows)}
    groups = {}
    raw = 0
    for d,c in sorted(coeff.items()):
        if not c:
            continue
        pattern = tuple(ids[x] for x in range(d,X+1,d) if x in ids)
        if pattern:
            raw += 1
            slot = groups.setdefault(pattern,[d,0])
            slot[1] = red(slot[1]+c)
    compact = sorted([d,c] for d,c in groups.values() if c)
    rd = zeta(X,dict(compact))
    assert all(red(rd[x])==t for x,t in zip(rows,truth))
    # Adversarial, deterministic subsets preserving the d<=5 membership vector.
    pools = defaultdict(list)
    for x in rows:
        pools[x%3==0,x%5==0].append(x)
    rotate = {x:y for pool in pools.values() for x,y in zip(pool,pool[1:]+pool[:1])}
    E = [x for x in rows if (x*1103515245+N)%1009<503]
    F = [rotate[x] for x in E]
    def answer(A):
        ans = [sum(x%d==0 for x in A) for d in range(1,6)]
        return [ans,sum(p[x] for x in A),red(sum(rd[x] for x in A))]
    pair = list(map(answer,[E,F]))
    assert pair[0][0]==pair[1][0]
    out = dict(X=X,N=N,K=K,Y=Y,mod=mod,rows=len(rows),direct=sum(truth),
               before_filter=sum(red(pure[x])!=t for x,t in zip(rows,truth)),
               main_errors=dict(bad),first=first,distinct=raw,merged=len(compact),
               rotated=pair,digest=sha256(json.dumps(compact).encode()).hexdigest())
    if keep:
        out['coefficients'] = compact
    return out


def main():
    results = []
    for X,N,Y in [(1600,2566,5),(100000,159236,5),(131072,196608,7),
                  (100000,150150,17),(222222,362000,31)]:
        K = 6
        data = setup(X,Y,K)
        for m in (2,3,4,5,6,0):
            results.append(audit(X,N,Y,m or K,m,data,X==1600))
    return {'holdout_X':[131072,222222], 'cases':results}


if __name__=='__main__':
    print(json.dumps(main(),ensure_ascii=False,indent=2))
