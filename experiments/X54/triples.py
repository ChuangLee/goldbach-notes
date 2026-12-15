"""Exact arithmetic for shared divisibility witnesses. Standard library only."""
from collections import Counter
from math import gcd, isqrt, log
import json


def cbrt(x):
    r = round(x ** (1/3))
    while r**3 > x:
        r -= 1
    while (r + 1)**3 <= x:
        r += 1
    return r


def primes(n):
    flags = bytearray(b'\1') * (n + 1)
    flags[:2] = b'\0\0'
    for i in range(2, isqrt(n) + 1):
        if flags[i]:
            flags[i*i::i] = bytes(1 + (n - i*i)//i)
    return flags


def masks(X):
    A = primes(X)
    z = cbrt(X)
    B = bytearray(b'\1') * (X + 1)
    for d in range(2, z + 1):
        if A[d]:
            B[d::d] = bytes(X//d)
    return A, B, z


def window(x, X, narrow):
    return 15*X < 20*x < 17*X if narrow else X < 2*x <= 2*X


def local(P, N, p):
    """Raw p,q differences. Never trial-divide the reflected value."""
    x = N-p
    counts = Counter(gcd(x, p-q) for q in P if q != p)
    counts.pop(1, None)
    W = sum(m*n for a, m in counts.items() for b, n in counts.items() if a*b % x == 0)
    return W, sum(counts.values())


def read(P, N, brute=False):
    out = {p: local(P, N, p) for p in P}
    if brute:
        for p, (w, _) in out.items():
            assert w == sum((p-q)*(p-r) % (N-p) == 0
                            for q in P if q != p for r in P if r != p)
    return out


def small_examples():
    examples = []
    for X, P, centers, narrow in (
        (8000, [5857, 4409, 4523], [10020, 11106], False),
        (390000, [313333, 301241, 293351], [606564, 624702], True)
    ):
        A, B, z = masks(X)
        assert all(A[p] and window(p, X, narrow) for p in P)
        assert all(B[n-p] and window(n-p, X, narrow) for p in P for n in centers)
        p, q, r = P
        assert all((p-q)*(p-r) % (n-p) == 0 for n in centers)
        assert all(n < 3*p < 2*n for p in P for n in centers)
        examples.append(dict(X=X, z=z, narrow=narrow, P=P, N=centers,
                             complements=[[n-p for p in P] for n in centers],
                             W=[[entry[0] for entry in read(P, n, True).values()] for n in centers]))
    # Remove the roughness assumption. All three centers keep the broad interval.
    X, P, centers = 500, [421, 251, 307], [676, 706, 744]
    p, q, r = P
    A, B, z = masks(X)
    assert all(A[v] and window(v, X, False) for v in P)
    assert all(window(n-v, X, False) for v in P for n in centers)
    assert all((p-q)*(p-r) % (n-p) == 0 for n in centers)
    bad = dict(X=X, P=P, N=centers, rough=[bool(B[n-p]) for n in centers])
    # Remove the size condition. A prime divides a difference.
    X, P, N = 100, [89, 23, 53], 100
    p, q, r = P
    A, B, z = masks(X)
    assert all(A[v] and B[N-v] for v in P)
    assert A[N-p] and (p-q)*(p-r) % (N-p) == 0
    return dict(two_centers=examples, no_rough=bad, no_size=dict(X=X, P=P, N=N, false_hit=N-p))


def trial(X, N, narrow=False):
    A, B, z = masks(X)
    P = [p for p in range(X//2+1, X+1) if A[p] and window(p, X, narrow)
         and window(N-p, X, narrow) and B[N-p]]
    observed = read(P, N, len(P) <= 180)
    W = {p: w for p, (w, _) in observed.items()}
    two_zero = sum(d == 0 for _, d in observed.values())
    zero = sum(w == 0 for w in W.values())
    K = sum(A[z+1:X//(z+1)+1])
    k2 = sum(A[z+1:isqrt(X)+1])
    T = int(X / log(X)**4)
    alive = P
    steps = []
    cur = W
    while alive:
        nxt = [p for p in alive if cur[p] > T]
        if len(nxt) == len(alive):
            break
        steps.append(len(alive) - len(nxt))
        alive = nxt
        cur = {p: w for p, (w, _) in read(alive, N).items()}
    # Target labels are first consulted here for the individual instance.
    G = {p for p in P if A[N-p]}
    anti = [p for p in P if p not in G]
    assert all(observed[p] == (0, 0) for p in G)
    assert read(anti, N) == {p: observed[p] for p in anti}
    assert len(G) <= two_zero <= len(G)+k2 and two_zero <= zero <= len(G)+K
    charge = sum(1 + isqrt(X*T)//a for a in range(z+1, X//(z+1)+1) if A[a])
    assert len(G) <= sum(steps) <= len(G)+charge
    return dict(X=X, N=N, z=z, narrow=narrow, addresses=len(P), direct=len(G),
                two_zero=two_zero, two_capacity=k2, triple_zero=zero, triple_capacity=K,
                pair_lower=max(0, two_zero-k2), triple_lower=max(0, zero-K),
                triples=sum(W.values()), T=T, rounds=steps, cost=charge,
                robust_lower=max(0, sum(steps)-charge), active_after_deleting_true_pairs=sum(W[p] for p in anti))


if __name__ == '__main__':
    baseline = [trial(x, 3*x//2) for x in (4000, 16000, 64000)]
    transfer = [trial(65536, 100002), trial(390000, 624702, True)]
    print(json.dumps(dict(examples=small_examples(), baseline=baseline, transfer=transfer), indent=2))
