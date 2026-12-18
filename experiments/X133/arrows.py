"""Older true representations that explain failures, grouped by the older sum."""
from array import array
from bisect import bisect_right
from math import isqrt, log
from collections import Counter
import json


def smallest_factors(n):
    v = array('I', range(n+1))
    for p in range(2, isqrt(n)+1):
        if v[p] == p:
            for j in range(p*p, n+1, p):
                if v[j] == j:
                    v[j] = p
    return v


def factors(v, n):
    while n > 1:
        p = v[n]
        yield p
        while n % p == 0:
            n //= p


def explain(N, primes, sp):
    domain = primes[:bisect_right(primes, N-3)]
    result = {}
    observed = set()
    k = Counter()
    direct = {q for q in domain if sp[N-q] == N-q}
    for q in domain:
        r = N-q
        if sp[r] == r:
            continue
        labels = list(factors(sp, r))
        k[len(labels)] += 1
        for p in labels:
            s = q+p
            assert s < N and (N-s)%(2*p) == 0
            result.setdefault(s, []).append(p)
            observed.add(s-p)
    assert direct.isdisjoint(observed) and len(direct)+len(observed) == len(domain)
    counts = dict(N=N, candidates=len(domain), covered=len(observed),
                  first_uncovered=min(direct) if direct else None, true_ordered=len(direct),
                  labels=sum(map(len, result.values())), rows=len(result),
                  repeated=sum(k for k in map(len, result.values()) if k > 1),
                  q_degrees=sorted(k.items()))
    return result, counts


def overlap(N, delta, a, b, sp):
    common = a.keys() & b.keys()
    exact, diff, tags = 0, 0, Counter()
    first = None
    for s in common:
        both = set(a[s]).intersection(b[s])
        exact += bool(both)
        tags.update(both)
        if len(a[s])*len(b[s]) > len(both):
            diff += 1
            if first is None or s < first[0]:
                first = [s, sorted(a[s]), sorted(b[s])]
    assert all(delta % p == 0 for p in tags)
    check = {}
    for p in factors(sp, delta):
        if p > 2:
            check[p] = sum(sp[t-p] == t-p for t in range(N-2*p, p+2, -2*p))
    assert +tags == +Counter(check)
    return dict(delta=delta, common=len(common), identical_rows=exact,
                identical_labels=sorted(tags.items()), different_rows=diff, first=first,
                leading_factor=round(sum(1/(p-1) for p in check if N%p), 6),
                different_per_X_log=round(diff*log(N)/N, 6))


def main():
    xs = (180, 10000, 100000, 500000, 2000000)
    steps = (2, 6, 30, 210)
    sp = smallest_factors(max(xs)+max(steps))
    primes = [i for i in range(3, len(sp), 2) if sp[i] == i]
    out = []
    for N in xs:
        a, counts = explain(N, primes, sp)
        if N == 180:
            # Enumerate old representations first, without factoring N-q.
            old = {(p+q, p) for p in primes[:bisect_right(primes, N)]
                   for q in primes[:bisect_right(primes, N)]
                   if p+q < N and (N-p-q)%(2*p) == 0}
            assert old == {(s, p) for s,v in a.items() for p in v}
        probes = []
        for delta in steps:
            b, _ = explain(N+delta, primes, sp)
            probes.append(overlap(N, delta, a, b, sp))
            del b
        out.append(dict(read=counts, probes=probes))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
