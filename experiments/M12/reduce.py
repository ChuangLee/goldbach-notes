"""Delete I rows while keeping the learned pair active, with unbounded mass."""
import json
import sys

import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog
from engine import World,HERE,data,group
from port import ports


def compress(w,dmax=63):
    model=json.loads((HERE/'model.json').read_text())['chosen']
    g=w.g
    P=ports(w,model['gate'])
    code=sp.csr_matrix(np.array(model['code'],float)[None,:])
    rows=sp.vstack([g.base[:(dmax+1)//2],g.twist(1e-9),code@P],format='csr')
    a,b,r=data(g,rows)
    r[:-2]=w.G
    a,c,_=group(a)
    end=len(b)-2
    def radius(ids):
        idx=ids+[end,end+1]
        A=a[idx]
        tol=r[idx].copy()
        col=np.zeros(len(idx))
        col[-1]=-tol[-1]
        tol[-1]=0.
        mat=sp.hstack([sp.vstack([A,-A]),np.tile(col,2)[:,None]],format='csc')
        res=linprog(np.r_[np.zeros(len(c)),1.],A_ub=mat,b_ub=np.r_[b[idx]+tol,-b[idx]+tol],method='highs')
        if not res.success:
            raise RuntimeError(res.message)
        return round(max(0.,float(res.fun)),5)
    live=list(range(end))
    start=radius(live)
    record=dict(N=w.n,dmax=2*end-1,tau=start)
    if start<=1:
        return record
    for i in reversed(range(end)):
        trial=[k for k in live if k!=i]
        if radius(trial)>1:
            live=trial
    return dict(**record,keep=[2*k+1 for k in live],final=radius(live),
                drop=[radius([j for j in live if j!=k]) for k in live])


if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        print(json.dumps(compress(World(n))),flush=True)
