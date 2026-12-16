"""Policies see four bucket sizes and composite marginal counts only."""
from fractions import Fraction
from heapq import nlargest
from math import comb


def tail(d, t, a, b):
    """Probability X>D_composite excess for X = random overlap."""
    if min(a, b) <= t:
        return Fraction(0)
    lo = max(t+1, a+b-d)
    den = comb(d, b)
    return Fraction(sum(comb(a,k)*comb(d-a,b-k)
                        for k in range(lo, min(a,b)+1)), den)


def regular(view):
    """Return one action per method, fixed before seeing any intersections."""
    plans = []
    for k, (d,left,right) in enumerate(view):
        t = sum(left.values()) + sum(right.values()) - d
        if t < 0:
            return {}
        if not left or not right:
            continue
        i = max(sorted(left), key=left.get)
        j = max(sorted(right), key=right.get)
        a,b = left[i],right[j]
        mu = Fraction(a*b, d)
        plans.append(((k,i,j),mu,t,tail(d,t,a,b)))
    if not plans:
        return {}
    return {
        'mass': max(plans,key=lambda row: row[1])[0],
        'slack': max(plans,key=lambda row: (-row[2],row[1]))[0],
        'gap': max(plans,key=lambda row: row[1]-row[2])[0],
        'tail': max(plans,key=lambda row: (row[3],row[1]-row[2]))[0],
    }


def interval(n,b):
    # 2N < 6x < 3N, split by floor(4*(6x-2N)/N).
    lo = max(n//3+1, ((8+b)*n+23)//24)
    hi = min(n//2-1, ((9+b)*n-1)//24)
    return lo,hi


def ap_count(lo, hi, step, residue):
    if lo>hi:
        return 0
    return (hi-residue)//step - (lo-1-residue)//step


def coarse_geometry(n, k, p, q):
    # Only congruences, oddness and the necessary p^2,q^2 size constraints.
    if p == q:
        return 0, 0, 0
    lo, hi = interval(n,k)
    ax = ap_count(max(lo,p*p),hi,2*p,p)
    ay = ap_count(lo,min(hi,n-q*q),2*q,n-q)
    a = (n*pow(p,-1,q)) % q
    if a%2 == 0:
        a += q
    u = ap_count(max(lo,p*p),min(hi,n-q*q),2*p*q,p*a)
    return u,ax,ay


def fine(view,n,width=32):
    """Add exact-factor policies. At most width CRT filters per bin, no rough-row list."""
    methods = regular(view)
    if not methods:
        return {}, 0
    scores = []
    calls = 0
    for k,(d,left,right) in enumerate(view):
        t = sum(left.values()) + sum(right.values()) - d
        best = nlargest(width,((a*b,-p,-q) for p,a in left.items() for q,b in right.items()))
        for prod,negp,negq in best:
            p,q = -negp, -negq
            u,ax,ay = coarse_geometry(n,k,p,q)
            calls += 1
            if u<=t or min(left[p],right[q])<=t:
                continue
            mu = Fraction(prod,d)
            weighted = Fraction(u*prod,ax*ay)
            scores.append(((k,p,q),mu-t,weighted-t))
    methods['crt_filter'] = max(scores,key=lambda row:row[1])[0] if scores else methods['gap']
    methods['crt_prior'] = max(scores,key=lambda row:row[2])[0] if scores else methods['gap']
    return methods,calls


def diagonal(view):
    # Only residue classes, no N, no prime list, no per-address data.
    options = []
    for k,(d,l,r) in enumerate(view):
        t=sum(l.values())+sum(r.values())-d
        if t<0:
            return None
        for i,a in sorted(l.items()):
            for j,b in sorted(r.items()):
                if i!=j:
                    options.append(((k,i,j),Fraction(a*b,d)-t))
    return max(options,key=lambda o:o[1])[0] if options else None
