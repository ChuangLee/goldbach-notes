"""Job 61. R4 relative tolerance grid and frontier on the diagonal."""
import sys
import time
import json
from pathlib import Path

import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'M11'))
from grid import Grid,data,nonempty
from interior import group,price
from family import direct

E=(.02,.05,.1,.2,.3)


def build(g,wide):
    if wide:
        mats=[g.full,g.family('CNT2'),g.family('CNT3')]
    else:
        mats=[g.family('I3'),g.twist(1e-9),g.family('CNT3')]
    a,b,r=data(g,nonempty(sp.vstack(mats,format='csr')))
    a,c,_=group(a)
    return a,b,r,c


def diagonal(a,b,r,c):
    # Unbounded nonnegative group masses, minimize common relative tolerance.
    col=np.zeros(len(b))
    col[-2:]=-r[-2:]**2
    rad=r.copy()
    rad[-2:]=0.
    mat=sp.hstack([sp.vstack([a,-a]),np.tile(col,2)[:,None]],format='csc')
    res=linprog(np.r_[np.zeros(len(c)),1.],A_ub=mat,b_ub=np.r_[b+rad,-b+rad],
                method='highs-ipm')
    if not res.success:
        raise RuntimeError(res.message)
    return float(res.fun)


def cap(q,eps,d):
    a,b,rad,c=q
    r=rad.copy()
    r[-2:]=r[-2:]**2*[eps,d]
    try:
        val,_,it=price(a,b,r,c,tol=2e-9,limit=140)
    except (RuntimeError,np.linalg.LinAlgError):
        val=direct(a,b,r,None,c)
    return None if val is None else round(float(val),4)


def main(n,which):
    g=Grid(n,.7)
    def emit(**kw):
        print(json.dumps(dict(mode='relax',N=n,**kw)),flush=True)
    if which in ('all','short'):
        n2,n3=map(float,np.bincount(g.c['Om'])[2:4])
        emit(info=dict(pi=len(g.m),n2=n2,n3=n3,sqrt_rel={
            k:round(v**-.5,4) for k,v in [('T',len(g.m)),('C3',n3),('C2',n2)]}))
    for wide in [False,True]:
        if which!='all' and which!=('wide' if wide else 'short'):
            continue
        q=build(g,wide)
        if wide:
            print(json.dumps(dict(mode='diagonal',N=n,min_rel=diagonal(*q))),flush=True)
        dead=set()
        for e in reversed(E):
            vals={}
            for d in reversed(E):
                start=time.monotonic()
                if any(x>=e and y>=d for x,y in dead):
                    v=None
                else:
                    v=cap(q,e,d)
                    if v is None:
                        dead.add((e,d))
                print(wide,e,d,v,round(time.monotonic()-start,2),file=sys.stderr,flush=True)
                vals[d]=v
            vals={d:vals[d] for d in E}
            if wide:
                emit(cut='I.7,CNT2,CNT3',Itol='R',del2=e,Bstar_by_del3=vals)
            else:
                emit(cut='I3,CNT3,T.0',Itol='R',eps=e,Bstar_by_del=vals)


if __name__=='__main__':
    main(int(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else 'all')
