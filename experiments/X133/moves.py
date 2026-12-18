"""Whole-menu test. All swaps are chosen before the prime subset is generated."""
from array import array
from collections import Counter
import hashlib
import json
import sys
from lift import sieve


def counts(values, X):
    assert len(values) < 65536
    row = bytearray(2*(X+1))
    for v in values:
        row[2*v] = 1
    conv = int.from_bytes(row, 'little')**2
    z = array('H')
    z.frombytes(conv.to_bytes(4*X+2, 'little'))
    if sys.byteorder == 'big':
        z.byteswap()
    return z


def freeze(X, z, T, L, W, balance):
    # Only the small factors are known at this point.
    V = set(range(3, X+1, 2))
    for p in range(3, z+1, 2):
        if p in V:
            V.difference_update(range(3*p, X+1, 2*p))
    tags = {q: sum(1 << i for i,t in enumerate(T) if t <= 2*q and t-q in V)
            for q in sorted(V) if 4*q >= X}
    tags = {q: mask for q, mask in tags.items() if mask}
    first = (X+3)//4
    ncell = (X-first+1)//L
    new, used, load = {}, set(), Counter()
    size = L*2
    for q in tags:
        idx = min((q-first)//L, ncell-1)
        lo = first+idx*L
        hi = X+1 if idx == ncell-1 else lo+L
        available = [a for a in range(lo+(q-lo)%W, hi, W) if a not in V and a not in used
                     and all(t != 2*a and t-a not in V and t-a not in used for t in T)]
        size = min(size, len(available))
        if not available:
            raise ValueError((q, idx, len(used), len(tags)))
        def increments(a):
            d = a-q
            return [d]+[2*d if t == 2*q else d+new[t-q]-(t-q)
                        for t in T if t == 2*q or t-q in new]
        def score(a):
            return (sum(load[s] for s in increments(a)) if balance else 0, abs(a-q), a)
        a = min(available, key=score)
        load.update(increments(a))
        used.add(a)
        new[q] = a
    assert all(t-a not in V and t-a not in used for a in used for t in T)
    assert len(used) == len(new) and used.isdisjoint(V)
    return V, tags, new, size, max(load.values(), default=0)


def test(X, T, z, L, W, balance):
    V, tags, swap, size, peak = freeze(X, z, T, L, W, balance)
    digest = hashlib.sha256(json.dumps([[q, tags[q], a] for q,a in swap.items()]).encode()).hexdigest()
    prime = sieve(X)
    P = {v for v in range(3,X+1,2) if prime[v]}
    assert P <= V
    checks = []
    initial = counts(V, X)
    # The unmodified count subtracted below leaves separate losses and gains.
    late = [P, {v for v in V if v in swap or v%7 < 2}, V-P]
    before = [counts(C, X) for C in late]
    for mask in range(1 << len(T)):
        off = {t for i, t in enumerate(T) if mask & (1 << i)}
        E = set(q for q in tags if mask & tags[q])
        def apply(S):
            return {swap[q] if q in E else q for q in S}
        image = apply(V)
        assert len(image) == len(V)
        assert all(Counter(v%m for v in image) == Counter(v%m for v in V)
                   for m in range(1,W+1) if W%m == 0)
        after = counts(image, X)
        unmodified = counts(V-E, X)
        lost = [c-a for c,a in zip(initial, unmodified)]
        gained = [c-a for c,a in zip(after, unmodified)]
        assert all(after[t] == 0 for t in off) and min(lost) >= 0 and min(gained) >= 0
        positives = [after[n] for n in range(X//2, X+1, 2) if n not in off]
        assert min(positives) > 0
        ub, where = max((max(lost[n], gained[n]), n) for n in range(0, 2*X+1, 2)
                        if n not in off)
        peaks = []
        for C,r in zip(late, before):
            A = apply(C)
            s = counts(A, X)
            assert all(-lost[n] <= s[n]-r[n] <= gained[n] for n in range(len(r)))
            assert all(s[t] == 0 for t in off)
            diff = [a-b for a,b in zip(s, r)]
            maximum = max((abs(d),i) for i,d in enumerate(diff) if i not in off)
            run, maxi = 0, 0
            for d in diff:
                run += d
                maxi = max(maxi, abs(run))
            assert run == 0
            peaks.append([len(E&C),[s[t] for t in T],maximum[0],maximum[1],maxi])
        checks.append(dict(mask=mask, least_other=min(positives), all_subsets_bound=ub,
                           where=where, subsets=peaks))
    return dict(X=X, z=z, T=T, W=W, L=L, balance=balance, count=len(V),
                primes=len(P), tag_count=len(tags), swaps_sha256=digest, lowest_free=size,
                peak_load=peak, primes_before=[before[0][t] for t in T], checks=checks)


if __name__ == '__main__':
    tests = []
    # Keep the first exhaustion of a finite cell, under both rules.
    failed = []
    for balance in [False, True]:
        try:
            freeze(36000, 37, [22210,28536,33974], 960, 6, balance)
        except ValueError as exc:
            failed.append(exc.args[0])
    assert len(failed) == 2
    for X,T,z,L,W in [(36000,[22210,28538],37,960,6),
                      (48000,[33890,33892],47,1024,6),
                      (48000,[33890,33892,33894],47,1024,2)]:
        for balance in [False, True]:
            tests.append(test(X,T,z,L,W,balance))
    print(json.dumps(dict(first_exhausted=failed,tests=tests), indent=2))
