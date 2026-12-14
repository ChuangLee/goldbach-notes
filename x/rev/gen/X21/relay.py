"""Exact budget and finite information tests. No prime-pair samples."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import lcm, prod


def log_bounds(a, n=24):
    """log(a) via 2 atanh, positive series for a>=1."""
    a = F(a)
    if a < 1 or n < 1:
        raise ValueError('need a >= 1, n >= 1')
    t = (F(a)-1)/(a+1)
    lo = 2*sum(t**(2*k+1)/(2*k+1) for k in range(n))
    return lo, lo + 2*t**(2*n+1)/((2*n+1)*(1-t*t))


def budget(theta=F(99,200), energy=F(1,10), delta=F(1,500)):
    """Round the lower bound down in units 1e-6. theta caps the prime row."""
    from math import isqrt
    theta, energy, delta = F(theta), F(energy), F(delta)
    if not F(1,3) < theta < F(1,2) or energy < 0 or not 0 <= 2*delta < F(1,2)-theta:
        raise ValueError('need 1/3 < theta, theta+2*delta < 1/2 and nonnegative cost')
    scale = 10**6
    c = F(57,100)
    assert log_bounds(1/c)[1] < c
    mass = 8*c-1
    floor = 4*log_bounds(3)[0]
    outside = 16*log_bounds(1/(2*theta))[1]
    slack = floor - outside - mass
    cost = F(isqrt(int(mass*energy*scale**2))+1,scale)
    def down(v):
        return int(v*scale//1)
    return dict(theta=str(theta), delta=str(delta), energy=str(energy), scale=scale,
                rough_min=down(floor), composite_max=str(mass), band_max=-down(-outside),
                square_max=-down(-cost), lower=down(slack-cost),
                forced_energy_min=down(max(slack,0)**2/mass),
                forced_excess_min=down(max(slack,0)))


def tail(cells, cap):
    """Positive excess over a hidden submeasure of mass <=cap. Fractional cells."""
    if cap < 0 or any(m < 0 for m,_ in cells):
        raise ValueError('negative mass')
    left, value, threshold = cap, F(0), F(0)
    for mass, diff in sorted(cells, key=lambda row: -row[1]):
        if diff <= 0:
            break
        take = min(mass,left)
        value += take*diff
        left -= take
        if not left:
            threshold = diff
            break
    dual = cap*threshold + sum(m*max(d-threshold,0) for m,d in cells)
    assert value == dual
    return dict(excess=str(value), threshold=str(threshold),
                square=str(sum(m*d*d for m,d in cells)))


def spike(rho):
    """P and S blocks. E[P]=E[S]=E[PS]=1; all excess is on rare cells."""
    rho = F(rho)
    if not 0 < rho <= F(1,2):
        raise ValueError('density outside (0,1/2]')
    cells = [(rho,F(1)), (1-rho,-rho/(1-rho))]
    assert sum(m*(1+d) for m,d in cells) == 1
    return dict(rho=str(rho), common=str(1+cells[1][1]), rare=2, cross=1,
                conditional_excess='1', **tail(cells,rho))


def interval(v):
    """All squarefree tags producing a squarefree residual form [forced,allowed]."""
    if max(v,default=0)>2:
        return None
    return ({i for i,a in enumerate(v) if a==2}, {i for i,a in enumerate(v) if a})


def check_words():
    count = 0
    for v in product(range(4), repeat=4):
        box = interval(v)
        for marks in product((0,1),repeat=4):
            selected = {i for i,a in enumerate(marks) if a}
            good = all(0<=a-b<=1 for a,b in zip(v,marks))
            assert good == (box is not None and box[0]<=selected<=box[1])
            count += 1
    return count


def local(p):
    """Match one prime of the mixed BV term against the second-moment factor."""
    if p <= 2:
        raise ValueError('odd local factor only')
    a = F(1,p-2)
    m = 1+a/(p-1)
    y = 1+(2*a+a*a)/p
    s = 1-F(1,(p-1)**2)
    beta = (1+a)**2/(p*y)
    assert m/s == y and (1+a)/((p-1)*m) == beta
    return beta


def sieve(primes, bound):
    """Small squarefree basis. Independent full subset expansion of the extremum."""
    basis = [frozenset(u) for k in range(len(primes)+1) for u in combinations(primes,k)
             if prod(u)<=bound]
    g = {p:local(p)/(1-local(p)) for p in primes}
    def weight(t):
        return prod((g[p] for p in t),start=F(1))
    total = sum(weight(t) for t in basis)
    lam = {d: (-1)**len(d)*prod(1+g[p] for p in d) *
           sum(weight(t) for t in basis if not t&d and t|d in basis)/total for d in basis}
    assert lam[frozenset()] == 1 and max(map(abs,lam.values())) <= 1
    quadratic = sum(lam[d]*lam[e]*prod(local(p) for p in d|e)
                    for d in basis for e in basis)
    assert quadratic == 1/total
    return dict(basis=len(basis), minimum=str(quadratic))


def project(measure, divisors, candidates=()):
    """Weighted orthogonal residual using exact fractions, even for singular data."""
    if any(m < 0 or w < 1 for w,m in measure.items()) or any(d < 2 for d in divisors):
        raise ValueError('need positive labels, nonnegative mass, divisors >= 2')
    divisors = sorted(set(divisors))
    additions = set(candidates) | {lcm(d,e) for d,e in combinations(divisors,2)}
    if any(a<2 for a in additions):
        raise ValueError('invalid candidate')
    rows = sorted(measure)
    def dot(x,y):
        return sum(measure[w]*a*b for w,a,b in zip(rows,x,y))
    def subtract(v, direction):
        t = dot(v,direction)/dot(direction,direction)
        return [a-t*b for a,b in zip(v,direction)]
    basis = []
    residual = [F(1)]*len(rows)
    for d in divisors:
        v = [F(w%d == 0) for w in rows]
        for b in basis:
            v = subtract(v,b)
        if dot(v,v):
            basis.append(v)
            residual = subtract(residual,v)
    norm = dot(residual,residual)
    dual = {w:measure[w]*r for w,r in zip(rows,residual)}
    assert sum(dual.values()) == norm
    assert all(sum(v for w,v in dual.items() if w%d==0)==0 for d in divisors)
    floor = sum(measure[w] for w in rows if all(w%d for d in divisors))
    # Rank a new column by the *actual* decrease, removing the old span first.
    gains = []
    for d in sorted(additions-set(divisors)):
        v = [F(w%d == 0) for w in rows]
        for b in basis:
            v = subtract(v,b)
        if dot(v,v):
            gain = dot(residual,v)**2/dot(v,v)
            if gain:
                gains.append((gain,d))
    gains.sort(key=lambda t: (-t[0],t[1]))
    return dict(rank=len(basis), immutable=str(floor), cost=str(norm),
                best=[dict(divisor=d, drop=str(g), after=str(norm-g)) for g,d in gains[:3]],
                leakage=str(norm-floor), dual={str(w):str(z) for w,z in dual.items()})


def report():
    return dict(budget=budget(), alternative=budget(delta=F(0)),
                project=project({2:F(1),3:F(1),6:F(1),7:F(1)},[2,3]),
                spike=[spike(F(1,n)) for n in (4,16,256)],
                interval_checks=check_words(), sieve=sieve([3,5,7,11,13],50))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--energy',type=F)
    parser.add_argument('--theta',type=F,default=F(99,200))
    parser.add_argument('--delta',type=F,default=F(1,500))
    parser.add_argument('--rho',type=F)
    parser.add_argument('--tail', type=argparse.FileType('r'),
                        help='JSON with cap and cells [[mass, signed residual], ...]')
    parser.add_argument('--project', type=argparse.FileType('r'),
                        help='JSON with weights {integer: mass} and divisors [2,...]')
    a = parser.parse_args()
    if a.project:
        args = json.load(a.project)
        out = project({int(k):F(str(v)) for k,v in args['weights'].items()},args['divisors'],args.get('candidates',[]))
    elif a.tail:
        args = json.load(a.tail)
        out = tail([(F(str(m)),F(str(d))) for m,d in args['cells']],F(str(args['cap'])))
    elif a.rho is not None:
        out = spike(a.rho)
    elif a.energy is not None:
        out = budget(a.theta,a.energy,a.delta)
    else:
        out = report()
    print(json.dumps(out, indent=2))
