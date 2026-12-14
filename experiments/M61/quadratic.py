"""Two quadratic scores. The reduced one is evaluated without any site collisions."""
from itertools import combinations
import json
import numpy as np
from trial import sieve, pack, example, check


def scores(v,w):
    n = len(v)
    lag = [sum(v[i]*w[i+j] for i in range(n-j)) for j in range(1,5)]
    a,b,c,d = lag
    # S replaces B^2. The two middle factors are never multiplied at one site.
    s = b
    for i,k in combinations(range(n-2),2):
        if k==i+2:
            s = s+2*v[i]*(v[k]+w[k]-1)*w[k+2]
        else:
            s = s+2*v[i]*w[i+2]*v[k]*w[k+2]
    return lag,4*(d-b*b)-a-c,4*(d-s)-a-c


def audit(v,w,lag,raw,reduced):
    g = [(1-x)*(1-y) for x,y in zip(v,w)]
    e = sum(v[i]*g[i+2]*w[i+4] for i in range(len(v)-4))
    assert np.all(reduced==raw+8*e)
    assert np.all(raw<=4*e+2*sum(g))
    assert np.all(reduced<=14*sum(g))
    return e


def run():
    ns = range(2**25+66,2**25+97,2)
    p = np.frombuffer(sieve(ns[-1])[0],dtype=np.uint8)
    n,h = 10,30030
    rows = []
    for N in ns:
        lo = N//4
        x = np.arange(lo+(lo%2==0),lo+N//32-(n-1)*h,2)
        v = [(1-p[x+i*h]).astype(np.int16) for i in range(n)]
        w = [(1-p[N-x-i*h]).astype(np.int16) for i in range(n)]
        lag,raw,red = scores(v,w)
        a,b,c,d = lag
        clean = (b<=2*a)&(c<=a+b)&(d<=2*b)&(d<=a+c)
        def totals(q,mask,scale):
            select = mask&(q>0)
            starts = x[select]
            ones = np.ones_like(starts)
            weights = (q[select].astype(int)+scale-1)//scale
            count = len(pack(starts,ones,h,n))
            forced = sum(y for _,y in pack(starts,weights,h,n))
            check(p,N,starts,n,h,weights)
            return dict(hits=len(starts),disjoint=count,forced=forced,sum=int(q[mask].sum()))
        masks = {'all':np.ones_like(clean),'subadditive':clean}
        panel = {mode:dict(raw=totals(raw,mask,6),reduced=totals(red,mask,14))
                 for mode,mask in masks.items()}
        gain = clean&(red>0)&(raw<=0)
        e = audit(v,w,lag,raw,red)
        assert np.all(e[gain]>0)
        rows.append(dict(N=N,starts=len(x),subadditive=int(clean.sum()),panel=panel,
                         gain=int(gain.sum()),example=example(p,N,x[gain],h,n)))
    return dict(n=n,h=h,rows=rows)


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
