"""R3 phase scan. Reuse completed grid points and propagate empty feasible sets."""
import sys,json,time
import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog
from grid import Grid,data,ROOT,nonempty
from interior import group,price

TH=(.1,.2,.25,.3,.35,.4,.45,.5)


def solve(grid,rows,method='highs-ipm',seconds=150):
    a,b,r=data(grid,nonempty(rows))
    if a.shape[0]>3300:
        z,count,_=group(a)
        v,_,_=price(z,b,r,count)
        return None if v is None else round(v,4)
    mat=sp.hstack([sp.vstack([a,-a]),np.r_[-b-r,b-r][:,None]],format='csc')
    sol=linprog(np.r_[np.zeros(a.shape[1]),-1.],A_ub=mat,b_ub=np.zeros(mat.shape[0]),
                bounds=(0,1),method=method,options=dict(time_limit=seconds))
    if not sol.success:
        raise RuntimeError(sol.message)
    z=sol.x[-1]
    return round(1/z-1,4) if z>0 else None


def scan(n,t):
    old={r['th2']:r['Bstar'] for r in map(json.loads,(ROOT/'x/rev/gen/R2/lp_cap.jsonl').read_text().splitlines())
         if r['N']==n and r['tau']==1 and 'fam' not in r}
    g=Grid(n,t)
    last=1
    for th in TH:
        start=time.monotonic()
        if last is None or old.get(th,1) is None:
            last=None
        elif t==.5 and th in old:
            last=old[th]
        else:
            last=solve(g,sp.vstack([g.full,g.twist(th)],format='csr'))
        print(json.dumps(dict(mode='phase',N=n,th1=t,th2=th,Bstar=last)),flush=True)
        print(n,t,th,last,round(time.monotonic()-start,2),file=sys.stderr,flush=True)


if __name__=='__main__':
    scan(int(sys.argv[1]),float(sys.argv[2]))
