"""Exact inertia at short prefixes. Integer square and triangle sums at longer prefixes."""
import json
import numpy as np
from ghost import sets, strides, legal, inertia


def array(n, k=None):
    U,V,B,p = sets(n)
    if k is None:
        k = len(U)//4
    w = strides(n,k)
    assert legal(n,w)
    x = np.asarray(U)
    pv = np.frombuffer(p, dtype=np.uint8)
    X = np.zeros((len(U),k),dtype=np.int16)
    # Limit temporary coordinate arrays.
    for i in range(0,k,64):
        W = np.asarray(w[i:i+64])
        for h in range(1,6):
            X[:,i:i+len(W)] += (6-h)*(pv[x[:,None]-h*W]+pv[x[:,None]+h*W])
    return x,np.searchsorted(x,V),np.searchsorted(x,B),X


def covariance(F,V,B):
    # Both sums are made independently. Each product and every partial sum is integral.
    F = F.astype(np.float64)
    assert len(F)*float(np.max(np.abs(F)))**2 < 2**52
    v = F[V]
    b = F[B]
    return (v.T@v-b.T@b).astype(np.int64)


def moments(M):
    k = len(M)
    t = int(M[0,0])
    assert k>=3 and np.all(np.diag(M)==t)
    A = M.copy()
    np.fill_diagonal(A,0)
    maxabs = int(np.max(np.abs(A)))
    # Exact double dots, then integer accumulation. The final comparison uses Python ints.
    assert k*maxabs**2 < 2**52 and (k*maxabs)**3 < 2**63
    F = A.astype(np.float64)
    sq = (F@F).astype(np.int64)
    S = int(np.trace(sq))
    R = int(np.sum(sq*A))
    gap = S*S-k*t*t*S-k*t*R
    return dict(k=k,t=t,S=S,R=R,pair=round(S/(k*(k-1)),5),
                triangle=round(R/(k*(k-1)*(k-2)),5),gap=gap,
                relative=round(gap/(S*S),7) if S else None)


def record(n):
    x,v,b,A = array(n)
    m = len(x)
    k = max(8,m//32)
    F = np.column_stack([np.ones(m,dtype=int), A[:,:k]])
    M = covariance(F,v,b)
    p,q,z,_ = inertia(M.tolist())
    base = dict(N=n,m=m,V=len(v),B=len(b),t=len(v)-len(b),k=k,
                w0=strides(n,1)[0],inertia=[p,q,z],smallest_entry=int(M.min()))
    H = 1-2*(A%2)
    tri = covariance(H,v,b)
    # Same sign for the same input in both channels. No row of the first interval is probed.
    sample = np.random.Generator(np.random.PCG64(42))
    G = 1-2*sample.integers(0,2,size=H.shape,dtype=np.int64)
    control = covariance(G,v,b)
    base['parity'] = moments(tri)
    base['half_prefix'] = moments(tri[:m//8,:m//8])
    base['random'] = moments(control)
    # Only now open alignment, for the audit.
    base['actual'] = len(set(b)-set(v))
    base['support'] = len(set(b)^set(v))
    assert q<=base['actual'] and base['support']==base['t']+2*base['actual']
    return base


if __name__ == '__main__':
    print(json.dumps([record(n) for n in (65528,65536,65542,131072,262144,
                                          524288,1048576,2097152,4194304)], indent=2))
