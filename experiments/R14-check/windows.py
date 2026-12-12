"""Exact independent checks for the shifts and the conditional projections."""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod

from check import b2, direct_counts, divisors


def shifted(w):
    ps = tuple(p for p in (2, 3, 5) if p <= w)
    period = prod(ps)
    div = divisors(ps)
    dvals = {}
    for c in range(period):
        def good(n):
            return int(gcd(n-c, period) == 1)

        # Directly enumerate positive ordered pairs, allowing odd c as an endpoint test.
        for n in range(1, 2*period+1):
            theta = prod(p-2+((n-2*c) % p == 0) for p in ps)
            measured = sum(good(a)*good(n-a) for a in range(1, n)) - F(n*theta, period)
            calc = F(-good(0)*good(n))
            for d, e in product(div, repeat=2):
                t = gcd(d, e)
                if (n-2*c) % t:
                    continue
                u, v = d//t, e//t
                modulus = t*u*v
                a = c+d*(((n-2*c)//t)*pow(u, -1, v) % v)
                calc += ((-1)**(len(div[d])+len(div[e]))
                         * F(b2(-a, modulus)-b2(n-a, modulus), 2*modulus))
            assert calc == measured, ("(10)", w, c, n)
            if n > period:
                assert dvals[c, n-period] == measured
            else:
                dvals[c, n] = measured

    odds = range(1, period, 2)
    bs = {n: {x: sum(a % period == x for a in range(1, n))-F(n, period) for x in odds}
          for n in range(2, period+1, 2)}
    for family in ("all", "units", "asymmetric"):
        sets = {p: set(range(p)) if family == "all" else
                set(range(1, p)) if family == "units" else {0, 1} for p in ps[1:]}
        shifts = [c for c in range(0, period, 2) if all(c % p in s for p, s in sets.items())]
        for n, m in product(bs, repeat=2):
            actual = sum(dvals[c,n]*dvals[c,m] for c in shifts) / len(shifts)
            total = F(0)
            for x, y in product(odds, repeat=2):
                residues = (x, n-x, y, m-y)
                prob = prod(1-F(len({a % p for a in residues} & s), len(s))
                            for p, s in sets.items())
                total += bs[n][x]*bs[m][y]*prob
            assert actual == total, ("(11)", w, family, n, m)
    if w == 3:
        for c in (0, 2, 4):
            left = [dvals[c,n] for n in (6,2,4)]
            right = [dvals[c,n] for n in (6,4,2)]
            raw = sum(a*b for a,b in zip(left,right))/3
            centered = raw-sum(left)*sum(right)/9
            print(f"shift c={c} D={','.join(map(str,left))} raw={raw} cov={centered}")
    print(f"w={w}: (10) {2*period*period} points, (11) {3*(period//2)**2} shift averages",
          flush=True)


def check_generating(primes):
    dmap = divisors(primes[1:])
    period = prod(primes)
    q = period//2
    seq = [0]*q
    for d, fs in dmap.items():
        for j in range((d-1)//2, q, d):
            seq[j] += (-1)**len(fs)
    assert seq == [int(gcd(2*j+1, period) == 1) for j in range(q)]
    for n in range(1,q+1):
        count = sum(seq[j]*seq[n-1-j] for j in range(n))
        clean = sum(seq[j]*seq[n-1-j] for j in range(1,n-1))
        direct = sum(1 for a in range(1,2*n) if gcd(a,period)==gcd(2*n-a,period)==1)
        assert count == direct and clean == count-2*seq[n-1]+int(n==1)


def projection(primes, compare_direct):
    odd = primes[1:]
    q = prod(odd)
    if compare_direct:
        full = direct_counts(primes)[0]
    energies = {}
    for length in (1, 2):
        for fs in combinations(odd, length):
            d = prod(fs)
            raw = direct_counts((2,)+fs)[0]
            vec = [raw[x if x%2==0 else x+d] for x in range(d)]
            scale = F(1, 2*d)
            for p in odd:
                if p in fs:
                    continue
                inv = pow(p, -1, d)
                vec = [a-vec[x*inv % d] for x,a in enumerate(vec)]
                scale *= F(p-1, p)
            if compare_direct:
                sums = [0]*d
                for n in range(0,2*q,2):
                    sums[n % d] += full[n]
                assert all(a*scale == F(b*d, 2*q*q) for a,b in zip(vec,sums))
            energies[fs] = sum(a*a for a in vec)*scale*scale/d
    single = sum(energies[p,] for p in odd)
    pair = sum(energies[p,r]-energies[p,]-energies[r,] for p,r in combinations(odd,2))
    result = single+pair
    if compare_direct:
        assert result <= F(sum(x*x for x in full[::2]), q*(2*q)**2)
    print(f"largest prime={primes[-1]} singles={single} pairs={pair} LB={result} floor={result//1}",
          flush=True)
    return result


if __name__ == "__main__":
    for w in (3, 5):
        shifted(w)
    check_generating((2,3,5,7))
    primes100 = tuple(n for n in range(2, 101) if all(n%d for d in range(2,isqrt(n)+1)))
    for w in (5,7,11,13,100):
        val = projection(tuple(p for p in primes100 if p <= w), w < 100)
        if w == 100:
            assert val//1 == 5082177
