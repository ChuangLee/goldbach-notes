"""Build and independently check three-center tables of genuine primes."""
from collections import Counter
from math import isqrt
from pathlib import Path
from hashlib import sha256
import json
import sys

from triples import cbrt, local


def odd_tables(X):
    """A[t//2] is primality for odd t. B[t//2] is roughness for odd t."""
    n = (X+1)//2
    A = bytearray(b'\1') * n
    A[0] = 0
    for d in range(3, isqrt(X)+1, 2):
        if A[d//2]:
            j = d*d//2
            A[j::d] = bytes((n-j+d-1)//d)
    B = bytearray(b'\1') * n
    for d in range(3, cbrt(X)+1, 2):
        if A[d//2]:
            j = d//2
            B[j::d] = bytes((n-j+d-1)//d)
    return A, B


def run(X, centers, export=None):
    assert all(n % 2 == 0 for n in centers)
    A, B = odd_tables(X)
    z = cbrt(X)
    small = [a for a in range(z+1, isqrt(X)+1) if a % 2 and A[a//2]]

    def factor(x):
        a = next(d for d in small if x % d == 0)
        b = x//a
        assert a*b == x and A[b//2] and b > z
        return a, b

    # Fixed common domain, then constraints added in center order.
    lo = max(X//2+1, max(centers)-X)
    hi = min(X, min(centers)-(X//2+1))
    prefix = [0] * len(centers)
    P = []
    for p in range(lo | 1, hi+1, 2):
        if not A[p//2]:
            continue
        for j, n in enumerate(centers):
            t = (n-p)//2
            if not B[t] or A[t]:
                break
            prefix[j] += 1
        else:
            P.append(p)
    # The opponent generator may use the factorization. The local check below uses only p-q.
    E = {p:[factor(n-p) for n in centers] for p in P}
    steps = []
    while P:
        D = [Counter(a for p in P for a in set(E[p][j])) for j in range(len(centers))]
        nxt = [p for p in P if all(D[j][a] >= 2 and D[j][b] >= 2
                                   for j, (a, b) in enumerate(E[p]))]
        if len(nxt) == len(P):
            break
        steps.append(len(P)-len(nxt))
        P = nxt
    out = dict(X=X, z=z, N=centers, domain=[lo, hi], prefix=prefix, rounds=steps, core=len(P))
    if not P:
        return out
    minimum, counts = [], []
    # A direct certificate for every row in every center. q and r may coincide.
    for j, n in enumerate(centers):
        owners = {}
        for p in P:
            for a in set(E[p][j]):
                pair = owners.setdefault(a, [])
                if len(pair) < 2:
                    pair.append(p)
        weight = []
        for i, p in enumerate(P):
            a, b = E[p][j]
            q = next(t for t in owners[a] if t != p)
            r = next(t for t in owners[b] if t != p)
            assert (p-q)*(p-r) % (n-p) == 0
            val = (1+(a!=b))*(D[j][a]-1)*(D[j][b]-1)
            if i % max(1, len(P)//32) == 0:
                assert local(P, n, p)[0] == val
            weight.append(val)
        minimum.append(min(weight))
        counts.append(sum(weight))
    # All center differences are z-smooth, so a witness cannot recur.
    for j, n in enumerate(centers):
        for m in centers[:j]:
            x = abs(m-n)
            assert x > 0
            for d in range(2, z+1):
                while x % d == 0:
                    x //= d
            assert x == 1
    payload = (json.dumps(P, separators=(',', ':'))+'\n').encode()
    if export:
        Path(export).write_bytes(payload)
    out.update(minimum=minimum, triples=counts, sample=P[:8], sha256=sha256(payload).hexdigest())
    return out


if __name__ == '__main__':
    first = run(200000, [300300, 307230])
    W = 9699690
    failed = run(24*W, [35*W, 36*W, 37*W])
    hit = run(30*W, [44*W, 45*W, 46*W], sys.argv[1] if len(sys.argv) > 1 else None)
    print(json.dumps(dict(two=first, empty=failed, three=hit), indent=2))
