"""Direct integer checks of both sides of the two-label test, without recursion."""
from itertools import combinations
from math import prod
import json


def inspect(n, edges, p, b, den=10):
    # All marginals and conditional rates are given in units of 1/den.
    masks = range(1 << n)
    independent = [s for s in masks if all((s & e) != e for e in edges)]
    def weight(s):
        return prod(b[v] for v in range(n) if (s >> v) & 1)

    # Joint moments, then Boolean Möbius transform in 2n variables.
    joint = [0]*(1 << (2*n))
    for a in independent:
        for c in independent:
            joint[(a << n) | c] = (p**(a | c).bit_count() * weight(a & c)
                                   * den**(2*n-a.bit_count()-c.bit_count()))
    for v in range(2*n):
        bit = 1 << v
        for s in range(len(joint)):
            if not s & bit:
                joint[s] -= joint[s | bit]
    assert sum(joint) == den**(2*n)
    # Ordinary one-color independence polynomials for every induced subgraph.
    smallest = den**n
    for boost in independent:
        z = [0]*(1 << n)
        for t in independent:
            z[t] = ((-1)**t.bit_count() * p**(t & ~boost).bit_count()
                    * weight(t & boost) * den**(n-t.bit_count()))
        for v in range(n):
            bit = 1 << v
            for s in masks:
                if s & bit:
                    z[s] += z[s ^ bit]
        smallest = min(smallest, min(z))
    assert (smallest >= 0) == (min(joint) >= 0)
    return dict(min_atom_numerator=min(joint), atom_denominator=den**(2*n),
                min_shearer_numerator=smallest, shearer_denominator=den**n)


def main():
    n = 4
    pairs = [2**u + 2**v for u,v in combinations(range(n), 2)]
    cases = [(1,[1]*n), (1,[5]*n), (1,[8]*n), (1,[1,3,7,9]), (2,[3,5,7,8])]
    result = []
    for p, b in cases:
        good = 0
        for g in range(1 << len(pairs)):
            edges = [e for j,e in enumerate(pairs) if g >> j & 1]
            row = inspect(n, edges, p, b)
            good += row["min_atom_numerator"] >= 0
        result.append(dict(p_tenths=p, beta_tenths=b, graphs=64, accepted=good))
    examples = []
    for beta in (6,7):
        edges = [3,6,12,24,17]
        examples.append(dict(graph="C5", p_tenths=1, beta_tenths=beta,
                             **inspect(5, edges, 1, [beta]*5)))
    print(json.dumps(dict(four_vertices=result, examples=examples, mismatches=0), indent=2))


if __name__ == "__main__":
    main()
