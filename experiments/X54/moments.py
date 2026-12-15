"""X54. Exact Newton bits, an optimal binary correction, and first-prime controls."""
from pathlib import Path
from math import comb, factorial, isqrt
from hashlib import sha256
from collections import defaultdict
import json
import random


def parity_transform(x):
    """Rows j, columns u, entry [j subset u]. A square binary involution."""
    n = len(x)
    assert n and not n & (n-1)
    z = list(x)
    i = 1
    while i < n:
        for j in range(n):
            if not j & i:
                z[j] ^= z[j+i]
        i *= 2
    return z


def correct(bits, prices=None):
    """Minimum additive cost, including negative costs on recursive calls."""
    n = 1 << (len(bits)-1).bit_length()
    prices = [1]*n if prices is None else list(prices)
    assert 1 <= len(bits) <= len(prices)
    n = len(prices)
    if len(bits) == n:
        return parity_transform(bits)
    half = n//2
    if len(bits) <= half:
        # Split a short syndrome, if a larger ambient period was supplied.
        low, high = prices[:half], prices[half:]
        pair = [[min((low[j]*a+high[j]*(v^a), a) for a in (0,1))
                 for v in (0,1)] for j in range(half)]
        T = correct(bits, [c[1][0]-c[0][0] for c in pair])
        left = [c[t][1] for c,t in zip(pair,T)]
        return left + [a^t for a,t in zip(left,T)]
    T = parity_transform(bits[:half])
    costs = [prices[j+half]+(1-2*T[j])*prices[j] for j in range(half)]
    right = correct(bits[half:], costs)
    return [t^v for t,v in zip(T,right)] + right


def poly_mul(f,g):
    a = [0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            a[i+j] += x*y
    return a


def divide(f, B):
    f = list(f)
    q = [0]*max(0, 1+len(f)-len(B))
    for i in reversed(range(len(q))):
        q[i] = f[i+len(B)-1]
        for j,x in enumerate(B):
            f[i+j] -= q[i]*x
    return q, (f+[0]*len(B))[:len(B)-1]


def v2(x):
    return (x & -x).bit_length()-1


def obs(x,k,B,b):
    """Integer and modular parts in one vector. Division is only modulo 2^b."""
    z = 1 << b
    den = sum(c*x**i for i,c in enumerate(B))
    inv = pow(den,-1,z)
    return [x**i for i in range(k+1)]+[x**i*inv%z for i in range(len(B)-1)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def decode(vec,k,B,b):
    out = []
    f = [1]
    for j in range(k+len(B)):
        s = j+v2(factorial(j))
        if j <= k:
            Z = dot(f,vec[:k+1])
        elif s < b:
            q,r = divide(f,B)
            Z = dot(q,vec[:k+1])+dot(r,vec[k+1:])
        else:
            break
        assert Z % (1<<s) == 0
        out.append((Z>>s)&1)
        f = poly_mul(f,[-(2*j+1),1])
    w = correct(out)
    assert parity_transform(w)[:len(out)] == out
    return dict(bits="".join(map(str,out)),cost=sum(w),support=[i for i,c in enumerate(w) if c])


def table(X,N,U,z,k,r):
    # Public data read at the first endpoint. Complementary prime flags are not queried.
    assert 2*U*U>=X and U*U>=X and X<N<2*X and r==5
    sieve = bytearray([1])*(X+1)
    sieve[0:2] = bytes(2)
    for p in range(2,isqrt(X)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((X-p*p)//p+1)
    lo = max(N-X,X//2+1)
    hi = min(X,N-X//2-1)
    cols = [N-p for p in range(N-hi,N-lo+1) if sieve[p]]
    mu = [1]*(U+1)
    for p in range(2,U+1):
        if sieve[p]:
            for t in range(p,U+1,p):
                mu[t] *= -1
            for t in range(p*p,U+1,p*p):
                mu[t] = 0
    B = [0,0]+poly_mul(poly_mul([-N,1],[-N,1]),[-N,1])
    D = k+r
    bmax = D+1+v2(factorial(D))
    row = {x:obs(x,k,B,bmax) for x in cols}
    flags = dict.fromkeys(cols,0)
    divisor = dict.fromkeys(cols,0)
    cost = 0
    reports = [[]]
    for d in range(1,U+1):
        values = [0]*(D+1)
        for x in range(lo+(-lo)%d,hi+1,d):
            if x not in row:
                continue
            cost += 1
            if d>1:
                flags[x] |= int(d<=z) | (int(2*U*d>=X)<<1) | (int(x%(d*d)==0)<<2)
                divisor[x] += 1
            for i,v in enumerate(row[x]):
                values[i] += v
        reports.append(values)
    agg = [sum(mu[d]*reports[d][j] for d in range(1,U+1)) for j in range(D+1)]
    # Re-read only the tagged rows. The price of obtaining the tags is retained above.
    tagged = [[0]*(D+1) for _ in range(8)]
    for d in range(1,U+1):
        if not mu[d]:
            continue
        for x in range(lo+(-lo)%d,hi+1,d):
            mask = flags.get(x)
            if mask:
                for i,v in enumerate(row[x]):
                    tagged[mask][i] += mu[d]*v
    def reduced(mask):
        t = [v-sum(tagged[m][j] for m in range(8) if m & mask) for j,v in enumerate(agg)]
        return t[:k+1]+[v%(1<<bmax) for v in t[k+1:]]
    vec = reduced(7)
    raw = [decode(vec,k,B,b) for b in range(bmax+1)]
    omitted = {str(m):decode(reduced(m),k,B,bmax) for m in (5,3,1,0)}
    # Offline controls. A rotation reuses the same x reports and every publicly fixed mark.
    rng = random.Random(735133+X)
    groups = defaultdict(list)
    for x in cols:
        groups[flags[x]].append(x)
    wrong = []
    for group in groups.values():
        rng.shuffle(group)
        wrong += [(N-x,y) for x,y in zip(group,group[1:]+group[:1])]
    assert sorted(y for p,y in wrong)==sorted(cols)
    assert all(flags[N-p]==flags[y] for p,y in wrong)
    # Only the following audit reads primality of the complementary endpoint.
    truth = [x for x in cols if sieve[x]]
    reference = ''.join(str(sum(comb((x-1)//2,j) for x in truth)%2) for j in range(D+1))
    assert all(reference.startswith(entry['bits']) for entry in raw)
    assert sum(d==0 for d in divisor.values())==len(truth)
    def pack(t):
        return t[:k+1]+[v%(1<<bmax) for v in t[k+1:]]
    return dict(X=X,N=N,U=U,window=[lo,hi],first_primes=len(cols),
                raw_incidence=cost,flag_counts=[len(groups[m]) for m in range(8)],
                ap_hash=sha256(json.dumps([pack(a) for a in reports[1:]]).encode()).hexdigest(),
                polynomial=B,aggregate=pack(agg),marked=[pack(a) for a in tagged],clean=vec,
                precision=raw,kept_flags=omitted,
                actual=dict(G=len(truth),bits=reference,baseline_zero_divisors=sum(d==0 for d in divisor.values())),
                permuted=dict(in_window=sum(1 for p,y in wrong if p+y==N),
                              right_primes=sum(sieve[y] for p,y in wrong),
                              same_sum_G=sum(sieve[y] for p,y in wrong if p+y==N)))


def audit():
    checked = 0
    worst = []
    rng = random.Random(20261216)
    for n in (1,2,4,8,16):
        prices = [rng.randrange(-4,6) for i in range(n)]
        # All possible length-n words. The key is calculated by ordinary integer binomials.
        transform = [sum((comb(u,j)%2)<<j for j in range(n)) for u in range(n)]
        words = [(0,0,0)]
        for i in range(n):
            words += [(b^transform[i],w+1,c+prices[i]) for b,w,c in words]
        assert len(set(b for b,w,c in words))==1<<n
        prev = [0]
        for degree in range(n):
            size = 1<<(degree+1)
            tab = [[n+1,100000] for _ in range(size)]
            for bits,w,c in words:
                v = tab[bits%(size)]
                v[0],v[1] = min(v[0],w),min(v[1],c)
            for idx,(w,c) in enumerate(tab):
                bits = [(idx>>j)&1 for j in range(degree+1)]
                assert sum(correct(bits))==w and dot(correct(bits,prices),prices)==c
            jump = max(v[0]-prev[i%len(prev)] for i,v in enumerate(tab))
            prev = [v[0] for v in tab]
            assert max(prev)==1<<((degree+1).bit_length()-1)
            assert jump==1<<bin(degree).count('1')
            if n==16:
                worst.append([degree,max(prev),jump])
            checked += size
    cases = 0
    for D in range(20):
        for k in range(D+1):
            r = D-k
            B = [2*rng.randint(-1000,1000) for _ in range(r)]+[1]
            m = D+1+v2(factorial(D))
            w = [(rng.randrange(1,10000,2),rng.randint(-20,20)) for _ in range(28)]
            data = [(obs(x,k,B,m),a) for x,a in w]
            vec = [sum(a*y[j] for y,a in data) for j in range(D+1)]
            ref = ''.join(str(sum(a*comb((x-1)//2,j) for x,a in w)%2) for j in range(D+1))
            for precision in range(m+1):
                out = decode(vec,k,B,precision)
                assert ref.startswith(out['bits'])
                cases += 1
    return dict(syndromes_unweighted_and_signed=checked,integer_vectors_by_precision=cases,worst=worst)


if __name__=='__main__':
    plan = json.loads(Path(__file__).with_name('moment-plan.json').read_text())
    print(json.dumps(dict(check=audit(),results={
        group:[table(*t,plan['small_limit'],*plan['degree']) for t in plan[group]]
        for group in ('cases','holdout')}), indent=2))
