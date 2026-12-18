"""Independent positive-octant counts, then two tests of descent on the same m."""
from collections import Counter
from itertools import combinations
import json
from math import gcd, isqrt, prod
from pathlib import Path

BOUND = 1931
MODULI = (2, 4, 8, 16, 32, 64, 3, 9, 27, 5, 25, 7, 11, 72)


def lattice(m):
    """Q2=m^2 with positive a=2x+z, b=2y+z, c=z. Each orbit has 8 signs."""
    common = Counter()
    witness = {}
    for c in range(1, m // 6 + 1, 2):
        residual = m * m - 36 * c * c
        for b in range(1, isqrt(residual // 12) + 1, 2):
            a2 = residual - 12 * b * b
            a = isqrt(a2)
            if a * a == a2:
                assert a % 2
                d = gcd(a, b, c)
                common[d] += 1
                witness.setdefault(d, (a, b, c))
    return common, witness


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def local(h):
    count1, count2 = [0] * h, [0] * h
    for x in range(h):
        for y in range(h):
            for z in range(h):
                count1[(x*x + 48*y*y + 144*z*z) % h] += 1
                count2[((2*x+z)**2 + 12*(2*y+z)**2 + 36*z*z) % h] += 1
    assert count1 == count2
    return count1


def run():
    primes = {a for a in range(2, 2*BOUND) if prime(a)}
    selected = (1, 5, 7, 25, 35, 55, 85, 125, 187, 935, 1925)
    counts, rows = {}, []
    for m in range(1, BOUND + 1, 2):
        if m % 3 == 0:
            continue
        hist, examples = lattice(m)
        counts[m] = sum(hist.values())
        inert = sorted(p for p in primes if p % 3 == 2 and m % p == 0)
        union = sum((-1)**(r-1) * counts[m // prod(group)]
                    for r in range(1, len(inert)+1) for group in combinations(inert, r))
        inherited = sum(v for d,v in hist.items() if any(d % p == 0 for p in inert))
        assert inherited == union
        assert all(m % d == 0 and (m // d) % 3 == 1 for d in hist)
        if m % 3 == 2:
            assert union == counts[m]
        pairs = [(p, 2*m-p) for p in sorted(primes) if p < m and 2*m-p in primes]
        assert all(gcd(p,q) == 1 for p,q in pairs)
        restricted = [(p,q) for p,q in pairs if p != 3 and q != 3]
        norm = [(p,q) for p,q in restricted if p % 3 != 2 and q % 3 != 2]
        if m % 3 == 2:
            assert not norm
        else:
            assert norm == restricted
        row = dict(m=m, lattice=counts[m], primitive=hist[1], inert=inert,
                   by_gcd=dict(hist), inherited=union, goldbach_distinct=len(pairs),
                   goldbach_avoiding_3=len(restricted), after_norm_test=len(norm))
        if m in selected:
            row.update(witness_by_gcd=examples, pair=pairs[:1])
        rows.append(row)
    bad = [r for r in rows if r['m'] % 3 == 2]
    summary = dict(bound=BOUND, tested=len(rows), m_mod3_eq2=len(bad),
                   absent=sum(r['lattice']==0 for r in rows),
                   deviations_from_1_or_inert_prime=[r['m'] for r in rows if
                       (r['lattice']==0) != (r['m']==1 or (r['m'] in primes and r['m']%3==2))],
                   all_inherited_nonempty=sum(r['lattice']>0 for r in bad),
                   goldbach_distinct=sum(r['goldbach_distinct'] for r in bad),
                   avoiding_3=sum(r['goldbach_avoiding_3'] for r in bad),
                   norm_pass=sum(r['after_norm_test'] for r in bad))
    print(summary)
    for r in rows:
        if r['m'] in selected:
            print(r)
    obj = dict(summary=summary, modular_counts={h:local(h) for h in MODULI}, rows=rows)
    Path(__file__).with_name('descent.json').write_text(json.dumps(obj, separators=(',',':'))+'\n')


if __name__ == '__main__':
    run()
