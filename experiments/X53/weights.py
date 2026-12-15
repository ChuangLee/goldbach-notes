"""X53.  Construct adversaries and re-read them with pre-declared tests.
Run with Python 3 and numpy.  All inputs are integers in plan.json.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, prod, sqrt, comb
from pathlib import Path
import json
import random

import numpy as np

PLAN = json.loads(Path(__file__).with_name('plan.json').read_text())


def iroot(n, d):
    l, r = 0, 1
    while r ** d <= n:
        r *= 2
    while r-l > 1:
        m = (l+r)//2
        if m**d > n:
            r = m
        else:
            l = m
    return l


def table(n):
    sp = np.arange(n+1, dtype=np.int32)
    for p in range(isqrt(n), 1, -1):
        # descending writes retain the smallest prime divisor
        sp[p*p::p] = p
    pr = sp == np.arange(n+1)
    pr[:2] = False
    pairs = [int(p) for p in np.flatnonzero(pr[:n//2+1] & pr[n:n//2-1:-1])]
    return sp, pr, pairs


def blocks(n, k, pairs):
    groups = defaultdict(list)
    for p in pairs:
        groups[1 << (p.bit_length()-1)].append(p)
    for y, rows in sorted(groups.items()):
        m = len(rows)
        h = min(m, sqrt(m)*(n/y)**(k/(k+1)))
        yield y, rows, h, (m**(k+1)*y**(2*k) > n**(2*k))


def assign(n, k, pairs, mode):
    seed = PLAN["seed"] + n*11+k
    rng = random.Random(seed)
    f = {}
    pairs = list(pairs)
    for y, group, _, live in blocks(n, k, pairs):
        for p in group:
            q = n-p
            if mode=='double':
                active = len(group)*y**k > n**k and y>2*isqrt(n)
            else:
                active = not ((mode=='profile' and not live) or p**(3*k+1) <= 2**(3*k+1)*n**(2*k))
            if p == q or mode == 'erase' or not active:
                f[q] = F(0)
                continue
            a = n/p
            delta = min(0.5, a**(-2/(k+1)))
            if mode=='double':
                delta = min(0.5,(len(group)*(n/y)**2)**(-1/(k+2)))
            # A dyadic reciprocal brackets the ideal probability within 2.
            h = 2
            while delta*h < 1:
                h *= 2
            big = rng.randrange(h) == 0
            f[p], f[q] = (F(0), F(h)) if big else (F(h, h-1), F(0))
    if mode == 'shift':
        # Reverse the same large-end list.  The two marginals are kept.
        P = [p for p in pairs if p < n-p]
        R = [f[n-p] for p in reversed(P)]
        f.update({n-p: v for p, v in zip(P, R)})
    assert all(p*p > n for p in f)
    if mode=='perturb':
        # Reopen small factors after orientation to exercise both correction terms.
        for p in (2,3,5,7,11,13):
            if p*p<=n:
                f[p]=F(128+p%5,128)
    return f


def expand(n, f, exact=False):
    if exact:
        v = [F(1)]*(n+1)
        for p, x in f.items():
            d=p
            while d<=n:
                for i in range(d,n+1,d):
                    v[i] *= x
                d*=p
    else:
        v = np.ones(n+1)
        for p, x in f.items():
            d=p
            while d<=n:
                v[d::d] *= float(x)
                d*=p
    v[0] = 0
    return v


def hadamard(x):
    a = list(x) + [0]*((1 << (max(1, len(x))-1).bit_length())-len(x))
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2*h):
            for j in range(i, i+h):
                a[j], a[j+h] = a[j]+a[j+h], a[j]-a[j+h]
        h *= 2
    return a


def cover(n, k, t, pr, sp):
    """Tables depend on one prime mask and on products. No q prime query.
    Squares are omitted on the whole interval, independent of p.
    """
    limit = n//t
    P = [p for p in range(t, 2*t) if pr[p]]
    Q = [n-p for p in P if isqrt(n-p)**2 != n-p]
    short, rest = [], []
    L, U = n-2*t+1, n-t
    for d in range(2, isqrt(U)+1):
        if not pr[d]:
            continue
        for r in range(max(d+1, (L+d-1)//d), U//d+1):
            q = d*r
            if isqrt(q)**2 == q or sp[r] < d or not pr[n-q]:
                continue
            # d is the least prime factor by generation.
            if d <= limit:
                short.append((d, r))
            else:
                rest.append((d, r))
    assert len({d*r for d,r in short+rest}) == len(short)+len(rest)
    assert not rest or k >= 2
    assert max(Counter(r for d,r in short).values(), default=0) <= 3
    occ, matching = Counter(), []
    for r, s in rest:
        assert r < s < t+1 and r > limit
        occ[r] += 1
        occ[s] += 1
        matching.append((occ[r], r, occ[s], s))
    addresses = [i*r for i,r,j,s in matching] + [j*s for i,r,j,s in matching]
    assert max(occ.values(), default=0) <= limit
    assert len(set(addresses)) == len(addresses) and max(addresses, default=0) <= 2*t
    cnt = Counter(x for p in P for x in range(p,n+1,p))
    clusters = [[x for x in range(p,n+1,p) if cnt[x] == 1] for p in P]
    return P,Q,short,matching,clusters


def observe(n,k,t,pr,v,tables):
    P,Q,short,matching,clusters = tables
    pref = np.cumsum(v)
    dmax = n//t
    base = max(max(abs(pref[n//d]-n//d), abs(v[d::d].sum()-n//d))
               for d in range(1,dmax+1))
    comp1 = sum(v[r]-1 for d,r in short)
    comp2 = sum(v[i*r]*v[j*s]-1 for i,r,j,s in matching)
    delta_q = sum(v[q]-1 for q in Q)
    comp1err = sum(v[d*r]-v[r] for d,r in short)
    comp2err = sum(v[r*s]-v[i*r]*v[j*s] for i,r,j,s in matching)
    h = [sum(v[x]-1 for x in row) for row in clusters]
    spec = hadamard(h)
    assert np.isclose(sum(x*x for x in spec),len(spec)*sum(x*x for x in h))
    margin = max(map(abs,spec))
    # Nonnegative weights. Compute max over ALL distinct k-subsets without enumerating.
    allq = sorted(v[q] for q in range(n-2*t+1,n-t+1))
    top = max(abs(1-x) for x in [allq[0],allq[-1],prod(allq[:k]),prod(allq[-k:])])
    D = max(base,abs(comp1)/3,abs(comp2),abs(delta_q),margin,top)
    # Only the audit below queries prime labels on both sides.
    true_q = [q for q in Q if pr[q]]
    m = len(true_q)
    assert len(Q)-len(short)-len(matching) == m
    actual = sum(v[q] for q in true_q)
    reconstructed = m+delta_q-comp1-comp2
    assert np.isclose(actual,reconstructed-comp1err-comp2err)
    charged = [q for q in true_q if v[q] > 0]
    if all(v[n-q]==0 for q in charged):
        assert sum(z*z for z in h)+1e-5 >= sum(len(row)**2
                for p,row in zip(P,clusters) if n-p in charged)
    return dict(m=m,visible=int(len(charged)),mass=actual,via_products=reconstructed,
                lifted_error=[comp1err,comp2err],prefix=base,components=[delta_q,comp1/3,comp2],
                H_sign=margin,H_energy=sqrt(sum(z*z for z in h)),max_k=top,D=D)


def exact_checks(n):
    sp, pr, pairs = table(n)
    records = []
    for k in PLAN['degrees']:
        f = assign(n,k,pairs,'root')
        v = expand(n,f,True)
        for a in range(1,n+1):
            for b in range(1,n//a+1):
                assert v[a]*v[b] == v[a*b]
        assert all(v[p]*v[n-p]==0 for p in pairs)
        loss = [sum(v[i]*v[m-i]-1 for i in range(max(1,m-n),min(n,m-1)+1))
                for m in range(2,2*n+1) if m != n]
        records.append(dict(k=k,other_integer_max=str(max(map(abs,loss)))))
    return dict(N=n,m=len(pairs),products=sum(n//a for a in range(1,n+1)),
                records=records)


def energy_witness(n,k,v,pr):
    # Every vertex in this block is a large prime. Its partner label is unused.
    q=np.arange(2*n//3+1,(3*n+3)//4)
    q=q[pr[q]]
    def elementary(values):
        c=[1.]+[0.]*k
        for x in values:
            for j in range(k,0,-1):
                c[j]+=c[j-1]*x
        return c[k]
    c=comb(len(q),k)
    if not c:
        return 0.
    w=elementary(v[q]**2)-2*elementary(v[q])+c
    assert w>=-1e-8*c
    return sqrt(max(w,0.)/(k*comb(len(q)-1,k-1)))


def study(n):
    sp,pr,pairs = table(n)
    rep = []
    arr = np.arange(2,n+1,dtype=np.int64)
    for k in PLAN['degrees']:
        t = iroot(n**(2*k),3*k+1)
        assert 4*t < n
        tables = cover(n,k,t,pr,sp)
        ys,hs = zip(*[(y,h) for y,rows,h,live in blocks(n,k,pairs)])
        trials = {}
        for mode in ['identity','erase','root','profile','shift','perturb']+(['double'] if k>=2 else []):
            f = {} if mode == 'identity' else assign(n,k,pairs,mode)
            v = expand(n,f)
            assert np.allclose(v[arr], v[sp[2:]]*v[arr//sp[2:]])
            g = sum(v[p]*v[n-p] for p in pairs)
            if mode not in ('identity','shift'):
                assert g == 0
            # Deliberately non-admissible control x,2x.
            col = np.sum(v[1:n//2+1]*v[2::2]-1)
            repeated = np.sum(v[1:n//2+1]**2-1)
            assert np.isclose(col+n//2, v[2]*(repeated+n//2))
            e=np.sum((v[1:n//2+1]-1)**2)
            assert np.isclose(e,(col+n//2)/v[2]-2*v[1:n//2+1].sum()+n//2)
            # k-point shift, with bounded incidence after division by k.
            shift = np.zeros(n-k+1)+1
            for i in range(k):
                shift *= v[1+i:n+2+i-k]
            vals = observe(n,k,t,pr,v,tables)
            trials[mode] = dict(pairs_left=g,collision=col,E=e,W=energy_witness(n,k,v,pr),shift_k=(shift-1).sum()/k,
                                mass_errors=vals)
        rep.append(dict(k=k,t=t,H=max(hs),Y_at_H=ys[hs.index(max(hs))],
                        tests=[len(tables[1]),len(tables[2]),len(tables[3])],modes=trials))
    return dict(N=n,pairs=len(pairs),k_rows=rep)


def stable(obj):
    if isinstance(obj,dict):
        return {k:stable(v) for k,v in obj.items()}
    if isinstance(obj,list):
        return [stable(v) for v in obj]
    if isinstance(obj,(np.floating,float)):
        return round(float(obj),6)+0.
    return obj


if __name__ == '__main__':
    out = {"exact":[exact_checks(n) for n in PLAN['exact']]}
    for kind in ('training','transfer'):
        out[kind] = [study(n) for n in PLAN[kind]]
    print(json.dumps(stable(out),ensure_ascii=False,separators=(',',':')))
