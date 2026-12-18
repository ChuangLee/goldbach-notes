"""A line of growing intervals. Exact endpoint tests cover whole width ranges."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import json

from palm import bursts, difference, connected, paths, clock


def source(R, g=1):
    u = [0, 4*g, 8*g, R+10*g]
    v = [0, g, 2*g, R+14*g, R+16*g]
    return tuple(sorted(x+s*y+(v[-1] if s<0 else 0) for x in u for y in v)
                 for s in (1, -1))


def dilation_signature(a, w):
    # Derivative of the union indicator. Coordinates are twice the originals.
    # Record every displacement as constant + slope * width.
    b = bursts(a, w)
    atoms = [(2*c[0], -1, 1) for c in b] + [(2*c[-1], 1, -1) for c in b]
    p = Counter()
    for x, u, f in atoms:
        for y, v, h in atoms:
            p[x-y, u-v] += f*h
    spans = sorted(c[-1]-c[0] for c in b)
    pores = sorted(c[0]-d[-1] for c, d in zip(b[1:], b))
    return {k:v for k,v in p.items() if v}, spans, pores


def check_all(a, b):
    tests = sorted({0} | {y-x for t in (a, b) for x,y in zip(t,t[1:])})
    assert difference(a) == difference(b)
    for w in tests:
        assert dilation_signature(a, w) == dilation_signature(b, w)
        assert connected(a, w) == connected(b, w)
    return tests


def moments(a, w):
    mass, mean, m2 = F(), F(), F()
    for c in bursts(a, w):
        m, z = c[-1]-c[0]+w, F(c[0]+c[-1], 2)
        mass += m
        mean += m*z
        m2 += m*(z*z+m*m/F(12))
    return mass, mean/mass, m2/mass


def second(a, s, t):
    _, x, xx = moments(a, s)
    _, y, yy = moments(a, t)
    return xx+yy-2*x*y


def activation():
    aa, bb = [2, 9, 9], [3, 6, 11]
    coeff = [0]*12
    for a in aa:
        coeff[a] += a
    for b in bb:
        coeff[b] -= b
    def diff(x):
        return sum(c*x**i for i, c in enumerate(coeff))
    assert diff(F(1, 2)) > 0 and diff(F(3, 4)) < 0
    q = coeff[:]
    for j in range(2):
        for i in range(1,len(q)):
            q[i] += q[i-1]
    lo, hi = F(0), F(1)
    for i in range(64):
        mid = (lo+hi)/2
        if diff(mid)>0:
            lo=mid
        else:
            hi=mid
    return dict(numerator=coeff, divided_by_one_minus_x_squared=q,
                p_threshold=round(float(1-mid), 12),
                p_low=['1/4', str(-diff(F(3,4))/20)],
                p_high=['1/2', str(-diff(F(1,2))/20)])


def kernel_centers():
    u = (0, 4, 9)
    a, b = u[1:]
    L = 13
    delta = F(-1, 6)
    def measured(left, right, s):
        if not right:
            return 0
        center = F(right[0]+right[-1], 2)
        width = L+right[-1]-right[0]
        return width*sum((x+s*delta-center)**2 for x in left)
    def read(weights):
        return sum(p*(measured(l,r,1)-measured(l,r,-1))
                   for l,r,p in weights)/(4*delta)
    report = []
    for rho in [F(0), F(1, 3), F(1)]:
        row = dict(rho=str(rho), k=[])
        for k in range(1,4):
            t = list(combinations(u,k))
            n = len(t)
            assert n == comb(3,k)
            val = read((l,r,(rho*(l==r)+(1-rho)/n)/n)
                       for l,r in product(t,repeat=2))
            assert val == [0, (1-rho)*4*b/9, L+b][k-1]*(a-F(b,2))
            row['k'].append(str(val))
        q = F(2, 5)
        def transition():
            states = [s for k in range(4) for s in combinations(u,k)]
            for r in states:
                for l in states:
                    prob = q**len(r)*(1-q)**(3-len(r))
                    for x in u:
                        prob *= rho*((x in l)==(x in r))+(1-rho)*(q if x in l else 1-q)
                    yield l,r,prob
        val = read(transition())
        assert val == q**3*(a-F(b,2))*(2*b+(L-b)*(q+(1-q)*rho))
        row['independent_q_2_5'] = str(val)
        report.append(row)
    return report


def main():
    report = {}
    a,b = source(7)
    report['A'], report['B'] = a,b
    report['regimes'] = check_all(a,b)
    grid = list(map(F,['1/2','1','5/4','7/4','2','5/2','6','7','11']))
    mixed = {}
    for s,t in combinations(grid,2):
        z = second(a,s,t)-second(b,s,t)
        assert (z != 0) == (s < 2 < t)
        if z:
            mixed[str(s)+','+str(t)] = str(z)
    report['unequal_second_moments'] = mixed
    # Match the sparse construction with different patterns and common spans.
    T = source(1061, 60)
    clouds = [[d+x+y for d,marks in [(0,[0,20]),(5000,[0,6,8,20]),
                                    (10200,[0,2,14,20])] for x in t for y in marks]
              for t in T]
    assert paths(clouds[0], 12) == paths(clouds[1], 12)
    report['transfer_regimes'] = check_all(*clouds)
    report['transfer_size'] = len(clouds[0])
    # Negative control. One shorter span desynchronizes the merging time.
    broken = [[d+x+y for d,marks in [(0,[0,20]),(5000,[0,6,8,18])]
               for x in t for y in marks] for t in T]
    assert difference(broken[0]) == difference(broken[1])
    widths = sorted({y-x for t in broken for x,y in zip(t,t[1:])})
    report['first_unmatched_span_regime'] = next(w for w in widths
                    if dilation_signature(broken[0],w)!=dilation_signature(broken[1],w))
    report['activation'] = activation()
    report['block_retention'] = kernel_centers()
    report['cost_numerators'] = []
    for t in T:
        s = sorted(map(len,bursts(t,120)))
        data = clock(sorted(t),840)
        output = sum(min(a,b) for a,b in product(s,repeat=2))
        assert output+len(t)==2*data['cost']
        report['cost_numerators'].append([s, output])
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
