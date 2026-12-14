"""Numerical proposals only. All retained inequalities and fillings admit integer checks."""
from fractions import Fraction
from math import lcm

import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint, linprog
from model import Model, start, dump


def scale(v):
    q = [Fraction(float(x)).limit_denominator(10000) for x in v]
    den = lcm(*(x.denominator for x in q))
    if den>1000000:
        den = 1000000
    return [den]+[int(round(x*den)) for x in q]


def tail(binary,m):
    from collections import Counter
    g,A,c = map(np.array,(m.g,m.A,m.c))
    best = [0]*55
    prices = []
    seeds = []
    histogram = []
    exceptions = Counter()
    p = start(binary,m,'learn',best,prices)
    for line in p.stdout:
        if line[0]!='?':
            histogram.append(list(map(int,line.split())))
            continue
        s,*mask = list(map(int,line.split()[1:]))
        u = np.array(m.mask(mask))
        assert sum(u)==s
        v = c-u
        target = A@v
        assert not np.any(target%2)
        half = target//2
        lp = linprog(-g,A_eq=A,b_eq=half,bounds=np.c_[v*0,v])
        assert lp.success
        price = scale(-lp.eqlin.marginals)
        prices.append(price)
        score = sum(abs(a)*int(b) for a,b in zip(m.residual(price),v))//price[0]
        score -= (score-int(g@v))%2
        if score>best[s]:
            sol = milp(-g,integrality=1,bounds=Bounds(v*0,v),
                       constraints=LinearConstraint(A,half,half),options={'mip_rel_gap':0.0})
            if sol.success:
                z = (2*np.rint(sol.x).astype(int)-v).tolist()
                low,high,value = m.validate(z)
                assert high==(sum(c)-s)//2 and low<=high
                if value>best[s]:
                    print(m.tag,'improve',s,value,low,high,len(prices),flush=True)
                    seeds.append(z)
                    best[s:] = [max(value,b) for b in best[s:]]
            if score>best[s]:
                exceptions[(s,score)] += 1
        print(best[s],*m.packet(price),file=p.stdin,flush=True)
        if len(prices)>5000:
            p.kill()
            raise RuntimeError(exceptions)
    p.stdin.close()
    assert p.wait()==0
    print(m.tag,'prices',len(prices),'exceptions',exceptions,'histogram',histogram,flush=True)
    return dict(prices=prices,goals=best,histogram=histogram,seeds=seeds)
