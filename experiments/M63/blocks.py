"""Finite bounds on unmarked pairs. All comparisons and roundings are rational."""
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
SCHEDULES = {
    100: [(4, 6), (9, 6), (16, 4), (22, 2), (30, 2), (43, 2), (64, 2), (100, 2)],
    119: [(4, 6), (9, 6), (15, 4), (27, 4), (37, 2), (53, 2), (78, 2), (119, 2)],
}


def primes(z):
    return [p for p in range(2,z+1) if all(p % j for j in range(2,isqrt(p)+1))]


def paired(n, z, start, length):
    """Count full periods included in [start,start+length)."""
    factors = primes(z)
    modulus = prod(factors)
    allowed = prod(p - (1 if n % p == 0 else 2) for p in factors)
    periods, rest = divmod(length, modulus)
    return dict(z=z, start=start, length=length, columns=len(factors), modulus=modulus,
                allowed=allowed, full_periods=periods, rest=rest,
                lower=periods*allowed + max(0, rest+allowed-modulus),
                upper=periods*allowed + min(allowed, rest))


def log_bounds(r):
    """Positive series for 2 atanh((r-1)/(r+1)), including a geometric tail."""
    assert r >= 1
    u = F(r-1, r+1)
    s = 2*sum(u**j/j for j in range(1, 50, 2))
    return s, s+2*u**51/(51*(1-u*u))


def cut(a,b,k):
    assert 2 <= a < b and k > 0 and k % 2 == 0
    # Rosser-Schoenfeld (3.17),(3.18) bound the sum of up to two hits per prime.
    mass = 2*log_bounds(F(b,a))[1]+F(100,529)*(F(1,a*a)+F(1,b*b))
    scale = 10**6
    s = F(-(-mass*scale//1),scale)
    t = s*F(10**a+1,10**a-1)
    # Taylor polynomial of odd order lies below exp(-t). Round down.
    density = sum((-t)**j/factorial(j) for j in range(20))
    v = F(density*scale//1,scale)
    assert 0 < v < 1
    penalty = s**(k+1)/(factorial(k+1)*v)
    # An upper bound on the total number of individual forbidden classes.
    slots = 11*10**b//(10*b)
    cost = sum(comb(slots,j) for j in range(k+1))
    extra = comb(slots,k+1)
    return s,v,penalty,cost,extra


def bound(plan, length):
    a = 2
    parts = []
    density = prod(1-F(1 if p == 2 else 2,p) for p in primes(100))
    loss = F(0)
    cost = 2*3**(len(primes(100))-1)
    extra = F(0)
    for b,k in plan:
        s,v,penalty,terms,gap = cut(a,b,k)
        parts.append(dict(lo=a,hi=b,k=k,mass_upper=str(s),density_lower=str(v)))
        density *= v
        loss += penalty
        cost *= terms
        extra += F(gap,terms)
        a=b
    rounding = cost*(1+extra)
    assert rounding.denominator == 1 and loss < 1
    main = density*(1-loss)
    minimum = length*main//1 - int(rounding)
    assert minimum > 0
    return dict(parts=parts,length=length,density_lower=str(density),loss_upper=str(loss),
                main_lower=str(main),rounding_upper=int(rounding),lower=minimum)


def run():
    assert F(23,10) < log_bounds(10)[0] and log_bounds(10)[1] < F(231,100)
    assert log_bounds(2)[1] < 1
    assert 2*F(125506,100000)/F(23,10) < F(11,10)
    # For each 946-digit even N, let ceil(N/4) <= a < N/2.
    length = 10**945//4
    rough = bound(SCHEDULES[119],length)
    z = 10**100
    # theta(2z)-theta(z) > .99 z, log(2z)<232, so more than z/250 choices.
    assert 1-F(3,460) > F(99,100) and F(99,100)/232 > F(1,250)
    labels = z//250
    each = bound(SCHEDULES[100],length//(4*z*z))
    # At most 9 prime factors > z in either summand. Count ordered labels.
    assert z**9 < 10**946 < z**10 and 2*z < length
    double = each['lower'] * labels*(labels-1)//81
    n = int(json.loads((HERE/'single.json').read_text())['N'],16)
    assert 10**945 <= n < 10**946 and n % 4 == 0
    full = paired(n,2162,3,n//2-3)
    return dict(period=full,rough119=rough,per_label100=each,
                labels_lower=labels,composite_pairs_lower=double)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('use Python without -O')
    data=run()
    raw=json.dumps(data,separators=(',',':'),sort_keys=True)+'\n'
    path=HERE/'blocks.json'
    if '--write' in sys.argv:
        path.write_text(raw)
    else:
        assert raw==path.read_text()
    for name in ('per_label100','rough119'):
        row=data[name]
        print(name,'loss bound (approx)',format(float(F(row['loss_upper'])),'.9f'),'main (approx)',
              float(F(row['main_lower'])),'rounding digits',len(str(row['rounding_upper'])))
    for v in [data['period']['lower'],data['rough119']['lower'],
              data['per_label100']['lower'],data['composite_pairs_lower']]:
        print(str(v)[:16],len(str(v)),'decimal digits')
