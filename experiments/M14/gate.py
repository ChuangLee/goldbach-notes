"""Necessary conditions on a single support. Folded leaf pairs in physical order."""
import sys
import math
import json
from collections import deque
import numpy as np
from band import Band


def gate(b,k,cap,tau=2.,D='A'):
    # A left hit at x forbids all right hits at y=x,...,x+2k-2.
    # Between left hits all available right hits can be admitted at no cost.
    # Each table is indexed by two counts in the present leaf pair.
    H=2*math.isqrt(b.N)
    assert b.N%(2*H)==0
    n=b.N//(2*H)
    target=b.cnt[0]-b.tol(D,tau)[0]
    lo=b.cnt-b.tol(D,tau)
    hi=b.cnt+b.tol(D,tau)
    rows=np.flatnonzero(b.tags[:,0]==-H)
    L=lo[rows]
    U=hi[rows]
    assert len(L)==2*n
    low=b.P[2*b.P<b.N-2*k+2]
    high=b.N-b.P[2*b.P>b.N]
    events=np.sort(np.r_[2*low,2*high+1])
    bins=np.split(events,np.searchsorted(events,2*H*np.arange(1,n)))
    free=0.
    pend=deque()
    for i,word in enumerate(bins):
        j=2*n-1-i
        a=np.arange(math.ceil(U[i]/cap)+1)
        z=np.arange(math.ceil(U[j]/cap)+1)
        pay=np.minimum(U[i],a[:,None]*cap)+np.minimum(U[j],z[None,:]*cap)
        pay[(a[:,None]*cap<L[i]-1e-9)|(z[None,:]*cap<L[j]-1e-9)]=-np.inf
        def start(v):
            s=np.full_like(pay,-np.inf)
            s[0,0]=v
            return s
        free=start(free)
        bound=free.copy()
        pend=deque((end,start(v)) for end,v in pend)
        for _,old in pend:
            np.maximum(bound,old,out=bound)
        for code in word:
            x=code//2
            while pend and pend[0][0]<x:
                np.maximum(free,pend.popleft()[1],out=free)
            if code%2:
                free[:,1:]=np.maximum(free[:,1:],free[:,:-1])
                np.maximum(bound,free,out=bound)
            else:
                pick=np.full_like(bound,-np.inf)
                pick[1:]=bound[:-1]
                pick[-1]=np.maximum(pick[-1],bound[-1])
                pend.append((x+2*k-2,pick))
                np.maximum(bound,pick,out=bound)
        free=(free+pay).max()
        best=free
        out=deque()
        for end,old in pend:
            score=(old+pay).max()
            if score>best:
                best=score
                out.append((end,score))
        pend=out
        if not np.isfinite(best):
            return None,i
    return float(best-target),None


def front(b,cap,tau,D):
    a,h=1,b.N//2
    while h-a>1:
        k=(a+h)//2
        v,_=gate(b,k,cap,tau,D)
        if v is not None and v>=-1e-8:
            a=k
        else:
            h=k
    v,i=gate(b,h,cap,tau,D)
    if v is not None and v>=-1e-8:
        return dict(N0=b.N,D=D,tau=tau,cap=cap,first_excluded=None)
    return dict(N0=b.N,D=D,tau=tau,cap=cap,first_excluded=h,pair=i,gap=v,
                preceding=gate(b,a,cap,tau,D)[0])


if __name__=='__main__':
    for N in map(int,sys.argv[1:]):
        b=Band(N)
        for D,tau in [('A',2),('A',1),('G',1)]:
            for cap in [2.,2.5,3.,4.,float(b.n)]:
                print(json.dumps(front(b,cap,tau,D)),flush=True)
