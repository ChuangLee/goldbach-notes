"""X128. python3 -B experiments/X128/rails.py > experiments/X128/rails.json
Exact finite word laws, then a finite arithmetic comparison. No third-party packages.
"""
import json
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
from random import Random


def first_obstruction(r, p):
    """First n with probability(no run of r zeroes) > q^(n-r+1)."""
    if p * (r + 1) <= 1:
        return None
    q = 1-p
    u = [F(1)]*r
    while True:
        n = len(u)
        val = sum(p*q**(j-1)*u[n-j] for j in range(1, r+1))
        m = n-r+1
        gap = val - q**m
        if gap > 0:
            return dict(n=n, no_run=str(val), other_empty=str(q**m),
                        gap=str(gap), rep_lower_rate=str(gap/m))
        u.append(val)


def trial(v, p):
    q = 1-p
    rate = p/(q*v[-1])
    assert 0 <= rate <= 1
    return rate, [F(1)]*len(v), [F(1)] + [x-p/q for x in v[:-1]]


def word_law(r, p, m=5):
    """Enumerate every possible X and Y, with exact probabilities."""
    q = 1-p
    h = m+r-1
    output = Counter()
    rates = set()
    for x in product((0, 1), repeat=h):
        def visit(i, v, mass, y):
            if not mass:
                return
            if i == m:
                output[y] += mass
                return
            rate, yes, no = trial(v, p)
            rates.add(rate)
            alpha = 0 if any(x[i:i+r]) else rate
            visit(i+1, yes, mass*alpha, y+"1")
            visit(i+1, no, mass*(1-alpha), y+"0")
        visit(0, [q**l for l in range(r)], p**sum(x)*q**(h-sum(x)), "")
    assert sum(output.values()) == 1 and len(output) == 2**m
    for y, mass in output.items():
        assert mass == p**y.count("1") * q**y.count("0")
    return dict(r=r, p=str(p), rates=list(map(str, sorted(rates))),
                Y={y: str(output[y]) for y in sorted(output)},
                adjacent_11=str(p**2), fixed_rate_11=str(p**2/q**(r-1)))


def sieve(n):
    table = bytearray([1])*(n+1)
    table[:2] = bytes(2)
    for d in range(2, isqrt(n)+1):
        if table[d]:
            table[d*d::d] = bytes((n-d*d)//d+1)
    return {i for i, flag in enumerate(table) if flag}


def paired(N, d, r, primes, p, rng):
    """One scale. For residues a != N-a, Y_i forbids X_i..X_{i+r-1}."""
    top = N+(r-1)*d
    labels = set()
    q = 1-p
    for a in range(d):
        if a >= (N-a) % d:
            continue
        # Include every index with a physical X or Y address. Pad X on the right.
        lo = (N-top-a)//d
        hi = (top-a)//d
        X = [rng.randrange(p.denominator) < p.numerator for _ in range(hi-lo+r)]
        v = [q**l for l in range(r)]
        for j, i in enumerate(range(lo, hi+1)):
            x = a+i*d
            y = N-x
            if X[j] and x in primes and x <= top:
                labels.add(x)
            rate, yes, no = trial(v, p)
            bit = not any(X[j:j+r]) and rng.randrange(rate.denominator) < rate.numerator
            if bit and y in primes and y <= top:
                labels.add(y)
            v = yes if bit else no
    return labels


def split(N, M, primes, p, rng):
    """One scale, the mod-3 matching. Diagonal prime loops and 3 are removed."""
    assert N % 6 == 4 and M % 6 == 2 and p <= F(1, 2)
    matched = set()
    labels = set()
    for a in sorted(primes-{3}):
        if a in matched:
            continue
        b = (N if a % 3 == 2 else M) - a
        if b == a:
            continue
        z = rng.randrange(p.denominator)
        if z < p.numerator:
            labels.add(a)
        if b in primes and b != 3:
            assert b not in matched and b > a
            matched.add(b)
            if p.numerator <= z < 2*p.numerator:
                labels.add(b)
    return labels


def compare(N, d, seed):
    assert N % 6 == 4 and d % 6 == 0
    targets = (N, N+d, N+d+4)
    P = sieve(targets[-1])
    rng = Random(seed)
    def edges(S):
        return [sum(t-a in S for a in S) for t in targets]
    def chain(delta, length):
        return [a for a in sorted(P-{2, 3}) if all(
            a+i*delta in P and N-a-i*delta in P and N-a-i*delta > 3
            for i in range(length))]
    starts = chain(d, 2)
    assert starts and not chain(d+4, 2)
    def row(S):
        return dict(primes_retained=len(S), ordered_representations=edges(S),
                    X11=sum(a in S and a+d in S for a in starts),
                    Y11=sum(N-a in S and N-a-d in S for a in starts),
                    Y1=sum(N-a in S for a in starts),
                    X00=sum(a not in S and a+d not in S for a in starts))
    # Preserve the true support for all comparisons.
    def iid(p):
        return {a for a in sorted(P) if rng.randrange(p.denominator) < p.numerator}
    out = {"all_primes":row(P), "iid_half": row(iid(F(1, 2))),
           "split_half":row(split(N, targets[-1], P, F(1, 2), rng)),
           "iid_third": row(iid(F(1, 3))),
           "paired_third":row(paired(N, d, 2, P, F(1, 3), rng))}
    assert out["split_half"]["ordered_representations"][::2] == [0, 0]
    assert out["paired_third"]["ordered_representations"][:2] == [0, 0]
    assert out["paired_third"]["Y1"] <= out["paired_third"]["X00"]
    # Pointwise certificate when N is absent. Count ordered pairs at N+d.
    s = out["split_half"]
    assert s["ordered_representations"][1] >= s["Y1"]-s["X00"]
    return dict(N=N, d=d, seed=seed, targets=targets, readings=out,
                full_chain_starts={h:[len(chain(h, m)) for m in range(1, 7)]
                                   for h in (d, d+4)},
                first_X=[starts[0], starts[0]+d], first_Y=[N-starts[0], N-starts[0]-d])


if __name__ == "__main__":
    data = dict(critical_words=[word_law(r, F(1, r+1)) for r in range(1, 5)],
                obstructions=[dict(r=r, p=str(p), first=first_obstruction(r, p))
                              for r, p in [(2,F(1,2)), (2,F(2,5)), (2,F(7,20)),
                                           (2,F(1,3)), (3,F(1,3)), (4,F(1,4))]],
                examples=[compare(N, d, 128+j) for j,(N,d) in enumerate(
                    [(120124,2310), (300304,30030), (600604,2310)])])
    print(json.dumps(data, indent=2))
