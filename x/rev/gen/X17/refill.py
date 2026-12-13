"""A replay on R18's N=2^20 only. Weighted slots, fixed endpoints, no fabricated factors."""
from array import array
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from heapq import heapify, heappush, heappop
from math import isqrt
from pathlib import Path
import json
import sys

N = 1 << 20
HERE = Path(__file__).resolve().parent


def pool():
    # Two distinct endpoints cannot share an odd factor since N is a power of two.
    f = array("I", range(N))
    for p in range(2, isqrt(N)+1):
        if f[p] == p:
            for n in range(p*p, N, p):
                if f[n] == n:
                    f[n] = p
    def labels(n):
        out = set()
        while n > 1:
            q = f[n]
            if q*q <= N:
                out.add(q)
            n //= q
        return out
    for a in range(3, N//2, 2):
        b = N-a
        if min(f[a], f[b])**3 > N:
            yield a, (f[a]==a)+(f[b]==b), labels(a), labels(b)


def energy(d):
    return sum(q * n * (n-1) for q,n in d.items())


def refill(rows, cap=3, lock=128, witness=False):
    # PP rows even with a small prime endpoint must go. Keep every other row once.
    source = Counter()
    kept = Counter()
    donors = defaultdict(list)
    erased = 0
    for a, primes, left, right in rows:
        tags = left | right
        source.update(tags)
        if primes == 2:
            erased += 1
        else:
            kept.update(tags)
            if primes == 1 and len(tags)==1 and a*a>N:
                q = next(iter(tags))
                if q > lock:
                    donors[q].append(a)
    # Never touch a protected tag. Refuse a prefix hit by deleted PP rows.
    add = Counter()
    def buy(q):
        i = kept[q] - base[q]
        if i >= (cap-1)*len(donors[q]):
            raise ValueError("missing recipient for prime %s" % q)
        add[donors[q][i % len(donors[q])]] += 1
        kept[q] += 1
    base = kept.copy()
    if any(source[q] != kept[q] for q in source if q <= lock):
        raise ValueError("removed a marked PP endpoint in the protected prefix")
    heap = [(2*q*kept[q],q) for q in donors]
    heapify(heap)
    for _ in range(erased):
        if not heap:
            raise ValueError("insufficient capacity")
        _,q = heappop(heap)
        buy(q)
        if kept[q]-base[q] < (cap-1)*len(donors[q]):
            heappush(heap, (2*q*kept[q],q))
    weights = {a:(0 if primes==2 else 1+add[a]) for a,primes,_,_ in rows}
    result = verify(rows, weights, lock)
    assert result["E2_after"] == energy(kept) and result["max_weight"] <= cap
    assert not result["changed_prefix"]
    if witness:
        result["extra"] = sorted(add.items())
    return result


def reprice(rows, cap=3, lock=128, witness=False):
    """Start again at zero outside protected rows. Pay for every tag of a row."""
    weights, tags, pool = {}, {}, []
    current = Counter()
    for a,p,left,right in rows:
        tags[a] = left|right
        if p == 2:
            weights[a] = 0
        elif min(tags[a]) <= lock:
            weights[a] = 1
            current.update(tags[a])
        else:
            weights[a] = 0
            pool.append((0,a))
    def price(a):
        return sum(2*q*current[q] for q in tags[a])
    heapify(pool)
    for _ in range(len(rows)-sum(weights.values())):
        # A stale price is a lower bound. Refresh only minima.
        while pool:
            value,a = heappop(pool)
            actual = price(a)
            if value == actual:
                break
            heappush(pool, (actual,a))
        else:
            raise ValueError("insufficient capacity")
        weights[a] += 1
        current.update(tags[a])
        if weights[a] < cap:
            heappush(pool, (price(a),a))
    result = verify(rows, weights, lock)
    assert not result["changed_prefix"] and result["max_weight"] <= cap
    assert result["E2_after"] == energy(current)
    if witness:
        result["weights"] = sorted(weights.items())
    return result


def barrier(source, s, bound=476):
    """First prefix excluding E/s² < bound/100 even with free unprotected tags.

    A weight unit on a non-PP row costs at least one tag. Ignore all upper
    capacities and row incidence constraints. The remaining problem is integer
    separable convex minimisation. Include even the primes missing in source.
    """
    primes = [p for p in range(3, isqrt(N)+1, 2) if p**3>N and
              all(p % r for r in range(3, isqrt(p)+1, 2))]
    def cost(k):
        fixed = Counter({p:source[p] for p in primes[:k]})
        rest = max(0, s-sum(fixed.values()))
        heap = [(0,p) for p in primes[k:]]
        if not heap and rest:
            return None
        total = energy(fixed)
        for _ in range(rest):
            delta,p = heappop(heap)
            total += delta
            heappush(heap, (delta+2*p,p))
        return total
    lo,hi = 0,len(primes)
    if not (cost(lo)*100 < bound*s*s and cost(hi) is None):
        raise ValueError("expected a feasible relaxation and a deficient full prefix")
    while hi-lo > 1:
        mid = (lo+hi)//2
        v = cost(mid)
        if v is None or v*100 >= bound*s*s:
            hi = mid
        else:
            lo = mid
    return dict(first=primes[hi-1], previous_min=cost(lo), new_min=cost(hi),
                threshold_hundredths=bound)


def lower_bound(rows, source, cap, lock):
    """Fractional last purchase. Each singleton tag can buy its second credit
    on at most cap copies of each actual singleton row. Ignore co-occurrence.
    """
    single = Counter(next(iter(l|r)) for _,p,l,r in rows if p!=2 and len(l|r)==1)
    fixed = Counter({q:n for q,n in source.items() if q <= lock})
    need = 2*len(rows)-sum(n+min(n, cap*single[q]) for q,n in fixed.items())
    total = Fraction(energy(fixed))
    def item(q,k):
        credit = 1+int(k < cap*single[q])
        return (Fraction(2*q*k,credit),q,k,credit)
    heap = [item(q,0) for q in source if q > lock]
    heapify(heap)
    rate = 0
    while need > 0:
        rate,q,k,credit = heappop(heap)
        total += min(need,credit)*rate
        need -= credit
        heappush(heap, item(q,k+1))
    # Independent supporting line at the last price. The two quadratic pieces
    # attain integer minima beside a vertex or at the join c.
    price = int(rate)
    assert price == rate
    dual = 2*price*len(rows)
    for q in source:
        c = cap*single[q]
        points = {c,0}
        for j in (1,2):
            t = (q+j*price)//(2*q)
            points.update((t,t+1))
        if q <= lock:
            points = {source[q]}
        dual += min(q*n*(n-1)-price*(n+min(n,c)) for n in points)
    assert dual == total
    return dual, price


def verify(rows, weights, lock):
    before, after = Counter(), Counter()
    changed = Counter()
    for a, primes, left, right in rows:
        w = weights[a]
        assert type(w) is int and w >= 0
        assert primes != 2 or w == 0
        before.update(left|right)
        after.update({q:w for q in left|right})
        if w != 1:
            for side,n in enumerate([a,N-a]):
                for d in range(1,lock+1):
                    if n % d == 0:
                        changed[side,d] += w-1
    s = len(rows)
    assert sum(weights.values()) == s
    raw = json.dumps(sorted(weights.items()),separators=(",",":")).encode()
    e0,e = energy(before),energy(after)
    floor, price = lower_bound(rows, before, max(weights.values()), lock)
    assert floor <= e
    prior = next(json.loads(l) for l in (HERE.parent/"R18/cv.jsonl").read_text().splitlines()
                 if json.loads(l)["N"]==N)
    assert s == prior["s"] and sum(p==2 for _,p,_,_ in rows) == prior["r"]
    assert round(e0/s**2,4) == prior["E2_over_s2"]
    return dict(N=N, s=s, removed_pp=prior["r"], locked=lock,
                max_weight=max(weights.values()), histogram=dict(sorted(Counter(weights.values()).items())),
                changed_prefix=[[j,d,n] for (j,d),n in sorted(changed.items()) if n],
                marks_before=sum(before.values()), marks_after=sum(after.values()),
                E2_before=e0, E2_after=e, denominator=s**2, relaxed=barrier(before,s),
                E2_lower=floor, dual_price=price, ratio_lower=round(floor/s**2,8),
                ratio=round(e/s**2,8), inside_gap=247*s*s < 100*e < 476*s*s,
                sha256=sha256(raw).hexdigest())


if __name__ == "__main__":
    method = reprice if "--reprice" in sys.argv else refill
    print(json.dumps(method(list(pool()),witness="--full" in sys.argv),separators=(",",":")))
