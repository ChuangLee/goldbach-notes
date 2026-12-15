"""Signed vs. negative mass for the reference simplex, independent of the N data."""
from math import log, pi, sqrt
import numpy as np
import json


def trial(k,n,rng):
    # Fix the largest log coordinate at 1. Successive uniform ratios.
    w = np.ones((k,n))
    w[1:] = rng.random(size=(k-1,n))
    np.cumprod(w,axis=0,out=w)
    total = w.sum(axis=0)
    if k==2:
        return 1./total
    # X19 (E): two smallest coordinates make a trapezoid. Complement
    # symmetry fixes the side of the largest. Prune impossible branches.
    rest = np.cumsum(w[::-1],axis=0)[::-1]
    idx,delta,sign = np.arange(n),np.ones(n),np.ones(n)
    for j in range(1,k-2):
        h = np.abs(delta)<rest[j,idx]
        idx = idx[h]
        size = w[j,idx]
        delta,sign = delta[h],sign[h]
        idx = np.tile(idx,2)
        delta = np.concatenate((delta+size,delta-size))
        sign = np.concatenate((sign,-sign))
    u,v = w[-1,idx],w[-2,idx]
    part = 2*sign*np.clip((u+v-np.abs(delta))/(2*u),0.,1.)
    return np.bincount(idx,weights=part,minlength=n)/total


def moment(k,reps,n,rng):
    batch = []
    for _ in range(reps):
        a = trial(k,n,rng)
        batch.append((a.mean(),np.maximum(-a,0.).mean()))
    mat = np.array(batch)
    v = mat.mean(axis=0)
    e = mat.std(axis=0,ddof=1)/sqrt(reps)
    return dict(k=k,signed=v[0],negative=v[1],se_signed=e[0],se_negative=e[1])


if __name__=='__main__':
    seed, reps, size = 413206,16,32768
    rng = np.random.default_rng(seed)
    threshold = (sqrt(1+8*log(2)**2)-1)/4
    four = pi**2/6*log(2)-.75*1.202056903159594
    out = [moment(k,reps,size,rng) for k in range(2,25,2)]
    assert abs(out[0]['signed']-log(2))<.002
    assert abs(out[1]['negative']-four)<.004
    print(json.dumps(dict(seed=seed,reps=reps,size=size,threshold=threshold,
       four=four,negative_through_24=four+sum(m['negative'] for m in out[2:]),
       model='reference simplex per layer, k=4 analytic, no tail extrapolation',layers=out),indent=1))
