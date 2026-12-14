"""Physical middle intervals for M65. This optional path alone needs NumPy."""
from functools import lru_cache
from math import isqrt
import numpy as np
from moments import accepts,CAP


@lru_cache(maxsize=1)
def sieve(root,z):
    # root**2 <= N < (root+1)**2. Store one byte per number.
    data=np.zeros((root+1)**2,dtype=np.uint8)
    mark=np.ones(root+1,dtype=bool)
    for p in range(2,root+1):
        if not mark[p]:
            continue
        mark[p*p::p]=False
        if p>z:
            data[p::p]+=1
    for p in range(2,z+1):
        if mark[p]:
            data[p::p]=255
    data.flags.writeable=False
    return data


def chunks(n,z):
    if not accepts('middleN',n) or not accepts('hitsieve',z):
        raise ValueError('unsupported interval')
    # All endpoints exceed sqrt(N), and 11^8 > 2^27.
    s=sieve(isqrt(n),z)
    for lo in range(((n+3)//4)|1,n//2,2**21):
        x=np.arange(lo,min(lo+2**21,n//2),2,dtype=np.int32)
        l,r=s[x],s[n-x]
        mask=(l!=255)&(r!=255)
        yield x[mask],l[mask],r[mask]


def matrices(n,z):
    """Cycle the right within x mod 210. Keep all rows and both histograms."""
    actual=np.zeros((CAP+1)**2,dtype=np.int64)
    shifted=actual.copy()
    first,last={},{}
    for x,l,r in chunks(n,z):
        if not len(x):
            continue
        if max(l.max(),r.max())>CAP:
            raise ValueError('hit limit exceeded')
        actual+=np.bincount((CAP+1)*l+r,minlength=actual.size)
        key=x%210
        order=np.argsort(key,kind='stable')
        u,v=l[order],r[order]
        starts=np.r_[0,1+np.flatnonzero(np.diff(key[order]))]
        ends=np.r_[starts[1:],len(x)]
        for a,b in zip(starts,ends):
            t=int(key[order[a]])
            if t in last:
                shifted[(CAP+1)*int(u[a])+last[t]]+=1
            else:
                first[t]=int(u[a])
            last[t]=int(v[b-1])
            shifted+=np.bincount((CAP+1)*u[a+1:b]+v[a:b-1],minlength=shifted.size)
    for t,j in last.items():
        shifted[(CAP+1)*first[t]+j]+=1
    return [m.reshape(CAP+1,CAP+1).tolist() for m in (actual,shifted)]


def grid(n,z,world):
    if not accepts('hitworld',world):
        raise ValueError('unknown world')
    return matrices(n,z)[world=='shift210']
