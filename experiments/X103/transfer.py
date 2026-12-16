"""Small witnesses for X103. All operations use integers or fractions."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import prod
import json


def lift(y, w, mu, h, degree, x, b):
    """Turn a strict improvement on a lower task into a top-level sign test.

    y is a Boolean cube, x is the list of projections of the finer objects.
    The primitive cost of b is presumed declared by the experiment.
    """
    dim = len(y[0])
    assert len(y)==len(set(y))==2**dim
    assert set(x)==set(y) and len(x)==len(b)
    assert sum(abs(mu[t]) for t in y)==1 and sum(abs(w[t]) for t in y)==1
    for j in range(degree+1):
        for ix in combinations(range(dim), j):
            assert sum(mu[t]*prod(t[i] for i in ix) for t in y)==0
    r = sum(mu[t]*h[t] for t in y)
    gain = r-max(abs(h[t]-v) for t,v in zip(x,b))
    assert gain>0
    a = {t:mu[t]/w[t] for t in y}
    low = {t:(mu[t]*h[t]-abs(mu[t])*(r-gain))/abs(w[t]) for t in y}
    c = {t:prod(t)*(gain-low[t]) for t in y}
    assert sum(w[t]*c[t] for t in y)==0
    for j in range(dim-degree,dim+1):
        for ix in combinations(range(dim),j):
            assert sum(a[t]*prod(t[i] for i in ix) for t in y)==0
    q = [a[t]*v+c[t] for t,v in zip(x,b)]
    assert all(prod(t)*v>=gain for t,v in zip(x,q))
    return dict(old_error=str(r),gain=str(gain),multiplier={str(t):str(a[t]) for t in y},
                correction={str(t):str(c[t]) for t in y},top=[str(v) for v in q])


def run():
    y = list(product((-1,1),repeat=3))
    w = {t:Q(prod(t),8) for t in y}
    # The two conditional two-bit failures see the same product with opposite signs.
    def bias(f,sign=None):
        return sum(w[t]*f(*t) for t in y if sign is None or t[-1]==sign)*(1 if sign is None else 2)
    assert [bias(lambda i,j,k:i*j,s) for s in [-1,1,None]]==[-1,1,0]
    for i,j in product(range(3),repeat=2):
        assert bias(lambda *t:t[i]*t[j])==0
    assert bias(lambda x,y,z:x*y*z)==1
    # The old worst case for the two-bit target can be supported on just one slice.
    mu = {t:2*w[t] if t[-1]==1 else Q(0) for t in y}
    h = {t:t[0]*t[1] for t in y}
    x = [t for t in y for _ in (-1,1)]
    b = [h[t]+Q(e,2) for t in y for e in (-1,1)]
    got = lift(y,w,mu,h,1,x,b)
    # A single full-support witness at one layer is not sufficient in general.
    points = [u for u in product(range(2),repeat=4) if sum(u)!=1]
    weights = {u:(-1)**sum(u)*(1-sum(u)) for u in points}
    pairs = {(0,1):1,(2,3):1,(0,2):-1,(1,3):-1}
    target = {u:pairs.get(tuple(i for i,j in enumerate(u) if j),0) for u in points}
    fine = [(u,v,Q(weights[u],2) if not any(u) else Q(weights[u]))
            for u in points for v in ((-2,2) if not any(u) else (target[u],))]
    assert all(weights.values())
    for i,j in product(range(6),repeat=2):
        assert sum(p*(u+(v,1))[i]*(u+(v,1))[j] for u,v,p in fine)==0
    for i in range(5):
        assert sum(target[u]*(u+(1,))[i] for u in points)==0
    new_error = max(abs(target[u]-Q(v,3)) for u,v,p in fine)
    assert new_error==Q(2,3)
    return dict(parity=dict(conditional=[-1,1],mixed=0,top=1),upgrade=got,
                obstruction=dict(points=len(points),top_still_hidden=True,
                                 old_error=1,new_error_at_most=str(new_error)))


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True))
