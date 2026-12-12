"""Job 50. One family per task. Checkpoints are one JSON record per result."""
import json
import sys
import time

import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog
from grid import Grid,data,nonempty
from interior import group,price

NAMES='base I3 I.6 I.7 TAU4 TAU4d.2 CNT2 CNT3 CNT23 CNT2d.2 RHO IIl II4 II16 II64 II16lo T.2 T.3 T.4 T.5'.split()
TH=(0.,.2,.3,.4)


def direct(a,b,r,tau,counts=None):
    if tau is None:
        column=np.r_[-b-r,b-r]
        rhs=np.zeros(len(column))
        ub=1.
    else:
        t=np.where(np.arange(len(b))<tau,r,0)
        column=np.tile(t-r,2)
        rhs=np.r_[b+t,-b+t]
        ub=2.
    mat=sp.hstack([sp.vstack([a,-a]),column[:,None]],format='csc')
    upper=np.full(a.shape[1],ub) if counts is None else counts*ub
    bd=np.column_stack([np.zeros(a.shape[1]+1),np.r_[upper,1. if tau is None else np.inf]])
    sol=linprog(np.r_[np.zeros(a.shape[1]),-1. if tau is None else 1.],A_ub=mat,b_ub=rhs,
                bounds=bd,method='highs-ipm',options=dict(time_limit=300))
    if not sol.success:
        raise RuntimeError(sol.message)
    v=sol.x[-1]
    return (1/v-1 if v>0 else None) if tau is None else v


def solve(g,rows,tau=None):
    a,b,r=data(g,rows)
    try:
        z,f,_=group(a)
        val,_,_=price(z,b,r,f,tau_at=tau,tol=2e-10 if a.shape[0]<3300 else 2e-8)
    except (RuntimeError,np.linalg.LinAlgError):
        val=direct(a,b,r,tau)
    return None if val is None else round(val,4)


def family(g,name):
    start=time.monotonic()
    F=nonempty(g.family(name))
    I=g.base
    B={}
    cache={}
    for i,th in enumerate(TH):
        if i and B[TH[i-1]] is None:
            B[th]=None
            continue
        t=max(th,float(name[1:])) if name.startswith('T.') else th
        if t not in cache:
            rows=[I,g.twist(t)]
            if not name.startswith('T.'):
                rows.append(F)
            cache[t]=solve(g,sp.vstack(rows,format='csr'))
            print(name,th,cache[t],round(time.monotonic()-start,2),file=sys.stderr,flush=True)
        B[th]=cache[t]
    if F.shape[0]:
        ts=solve(g,sp.vstack([I,F],format='csr'),I.shape[0])
        r=np.sqrt(np.asarray(F.multiply(F).sum(axis=1)).ravel())
        rel=float(sum(r)/max(sum(r*r),1))
    else:
        ts=0.
        rel=None
    return dict(mode='fam',N=g.n,fam=name,rows=F.shape[0],Bstar=B,taustar=ts,
                rel_sqrt=round(rel,4) if rel is not None else None,
                delta=round(ts*rel,4) if rel is not None and ts is not None else None)


if __name__=='__main__':
    names=sys.argv[2:] or NAMES
    level=max([.5]+[float(x[1:]) for x in names if x.startswith('I.')])
    grid=Grid(int(sys.argv[1]),level)
    for name in names:
        try:
            print(json.dumps(family(grid,name)),flush=True)
        except (RuntimeError,np.linalg.LinAlgError) as ex:
            print('retry',name,ex,file=sys.stderr,flush=True)
