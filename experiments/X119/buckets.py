"""X119. Arithmetic controls for BUCKET, not an estimate of an asymptotic.
U is applied before aggregation. Truth uses real primes, no synthetic weights.
"""
from collections import Counter
from math import log, exp, gcd, prod
from random import Random
import json
from use.check import sieve


def score(values, slots, N, h):
    half=N//2
    length=len(slots)
    count=(length+h-1)//h
    def index(x):
        return (1 if x>half else -1)*(1+slots[abs(x-half)-1]//h) if x!=half else 0
    bins=Counter(index(x) for x in values)
    same=sum(t*(t-1) for t in bins.values())
    mirror=sum(t*bins[-k] for k,t in bins.items())
    # Exact same populations on both halves. Rotate the right totals within
    # the equal-length buckets, leaving the last short bucket and center intact.
    full=length//h
    assert full>1
    shifted=mirror+2*sum(bins[-k]*(bins[k%full+1]-bins[k]) for k in range(1,full+1))
    return dict(width=h,bucket_count=2*count+1,twice_same_bucket=same,
                quadratic_score=len(values)-same,mirrored=mirror,
                shifted_same_sizes=shifted,occupied=len(bins))


def run(N):
    P=sieve(N)
    L=log(N)
    y=int(exp(L/log(L)))
    small=prod(n for n in range(2,y+1) if P[n])
    truth={x for x in range((N+2)//3,2*N//3+1) if P[x]}
    gated={x for x in truth if gcd(N-x,small)==1}
    direct=sum(N-x in truth for x in truth)
    assert sum(N-x in gated for x in gated)==direct
    slots=list(range(N//2-(N+2)//3))
    step=int(L**2)
    # Same widths in each comparison, including a wider control.
    widths=(1,int(L**1.5),step,8*step)
    def rows(values):
        group=[score(values,slots,N,h) for h in widths]
        for a in group:
            a['mirror_excess']=a['mirrored']-direct
            assert a['mirror_excess']>=0 and a['twice_same_bucket']>=0
        assert group[0]['mirror_excess']==group[0]['twice_same_bucket']==0
        return group
    coarse=rows(gated)
    raw=rows(truth)
    assert all(g['mirror_excess']<=r['mirror_excess'] for g,r in zip(coarse,raw))
    Random(119).shuffle(slots)
    scrambled=rows(gated)
    return dict(N=N,Y=y,prime_input=len(truth),after_gate=len(gated),exact_ordered=direct,
                continuous=coarse,without_gate=raw,permuted=scrambled)


if __name__=="__main__":
    print(json.dumps([run(n) for n in [1048576,314158,2**22]],sort_keys=True,indent=1))
