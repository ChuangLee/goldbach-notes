"""X128: independent marks that record the opposite site in a two-color comparison.
python3 -B experiments/X128/echo.py > experiments/X128/echo.json
"""
from collections import Counter
from itertools import product
from random import Random
import json
from rails import sieve


def exact(length):
    # Half-step path, both parity sublattices have the full product law.
    counts = [Counter(), Counter()]
    triples = Counter()
    for bits in product((0,1), repeat=2*length+1):
        marks = [a ^ b for a,b in zip(bits,bits[1:])]
        for side in (0,1):
            counts[side][tuple(zip(marks[side::2], bits[side:2*length:2]))] += 1
        if marks[0] and marks[2]:
            triples[int(bits[0] == bits[2]), marks[1]] += 1
    assert all(len(t) == 4**length and set(t.values()) == {2} for t in counts)
    assert set(triples) == {(0,0),(1,1)}
    return dict(rail_length=length, paths=2**(2*length+1), words_per_side=4**length,
                occurrences_per_word=2, equal_vs_present=matrix(triples))


def matrix(counter):
    return [[counter[i,j] for j in range(2)] for i in range(2)]


def demo(N, d, seed):
    assert N % 12 == 4 and d % 12 == 0
    P = sieve(N+d)-{2}
    rng = Random(seed)
    # Every odd vertex has a successor, which may be a virtual site.
    def successor(x):
        assert x % d != (N-x) % d
        return (N if x % d < (N-x) % d else N+d) - x

    bits = {x:rng.getrandbits(1) for x in sorted(P | {successor(t) for t in P})}
    active = {x for x in P if bits[x] != bits[successor(x)]}
    control = {x:rng.getrandbits(1) for x in sorted(P)}

    def score(col):
        edges = []
        for t in [N,N+d,N+d+4]:
            pairs = [(x,t-x) for x in sorted(active) if x <= t-x and t-x in active]
            edges.append(dict(target=t, unordered=len(pairs),
                              same=sum(col[x] == col[y] for x,y in pairs)))
        return edges
    def decode(col, step):
        # Both endpoints marked, middle address prime, no query of its mark to predict.
        xs = sorted(x for x in active if x+step in active and N-x in P)
        table = Counter((int(col[x] == col[x+step]), int(N-x in active)) for x in xs)
        return dict(step=step, trials=len(xs), equal_vs_present=matrix(table),
                    errors=table[0,1]+table[1,0], examples=[
                        [x,x+step,N-x,col[x],col[x+step],int(N-x in active)] for x in xs[:4]])
    edges = score(bits)
    assert edges[0]["same"] == edges[1]["same"] == 0
    true = decode(bits, d)
    assert true["errors"] == 0 and true["trials"] > 0
    # d+12 preserves residue mod 3 and mod 4. Reuse exactly the same population.
    return dict(N=N, d=d, seed=seed, odd_primes=len(P), active=len(active),
                retained_red=sum(bits[x] for x in active), edges=edges,
                iid_edges=score(control), prediction=true, shifted=decode(bits, d+12),
                iid_colors=decode(control, d))


if __name__ == "__main__":
    print(json.dumps(dict(exact=exact(6), examples=[
        demo(N, d, 1128+i) for i,(N,d) in enumerate([
            (120124,4620), (300304,60060), (600604,4620)])]), indent=2))
