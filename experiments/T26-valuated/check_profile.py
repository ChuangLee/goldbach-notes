"""Test the general single-pair formula and the conditional Smith exponents."""
from itertools import combinations
from random import Random

from profile import profile, signed_coefficients, valuation_from_counts
from table import PRIME, Table, points
from quotient import lookup as quotient_lookup


def check():
    rng = Random(26035)
    generic = smiths = quotient_checks = 0
    for n,p in PRIME.items():
        table = Table(n)
        for k,masks in enumerate(table.masks):
            if n<=9:
                pairs = [(i,j) for i in range(len(masks)) for j in range(i+1)]
            else:
                pairs = [(rng.randrange(len(masks)),rng.randrange(len(masks))) for _ in range(4)]
            for i,j in pairs:
                r,s = points(masks[i]),points(masks[j])
                target = table.index(k,i,j)
                direct = valuation_from_counts(signed_coefficients(n,r,s),p)
                assert direct==target==profile(n,r,s)[0]
                generic += 1
        # The independently tabulated j-minors directly generate the determinantal ideals.
        for k in range(min(5,n)+1):
            r = tuple(sorted(rng.sample(range(n),k)))
            s = tuple((1+x)%n for x in range(k))
            w,e = profile(n,r,s)
            assert e is not None
            sums = [0]
            for j in range(1,k+1):
                sums.append(min(table.lookup(u,v) for u in combinations(r,j) for v in combinations(s,j)))
            assert e == [y-x for x,y in zip(sums,sums[1:])] and sum(e)==w
            smiths += 1
        for k in range(n+1):
            sides = [rng.sample(range(n),k) for _ in range(2)]
            q = n//p
            counts = [[sum(x%q==b for x in side) for b in range(q)] for side in sides]
            exact,value = quotient_lookup(n,*counts)
            actual = table.lookup(*sides)
            assert actual == value if exact else actual >= value
            quotient_checks += 1
        table.close()
    # Exercise other orders and the full prime matrix without any table shortcut.
    for n,p in ((2,2),(3,3),(5,5),(7,7),(11,11),(32,2),(49,7),(81,3)):
        for k in range(min(5,n)+1):
            r,s = (tuple(sorted(rng.sample(range(n),k))) for _ in range(2))
            direct = valuation_from_counts(signed_coefficients(n,r,s),p)
            w,e = profile(n,r,s)
            assert w==direct
            if n==p:
                assert e==list(range(k))
            generic += 1
    print(f'general formula comparisons={generic}, Smith ideal comparisons={smiths}, quotient lookups={quotient_checks}, mismatches=0')


if __name__ == '__main__':
    check()
