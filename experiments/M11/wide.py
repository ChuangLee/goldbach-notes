"""Solve a single high-dimensional R3 grid point with sparse normal equations."""
import sys,json
from grid import Grid,data,nonempty
from interior import group,price
from scipy import sparse as sp

def single(n,t1,what):
    g=Grid(n,t1)
    if what=='tau':
        a=nonempty(g.full)
        cut=g.base.shape[0]
    else:
        a=nonempty(sp.vstack([g.full,g.twist(float(what))],format='csr'))
        cut=None
    z,b,r=data(g,a)
    z,c,_=group(z)
    print(z.shape,z.nnz,file=sys.stderr,flush=True)
    v,_,it=price(z,b,r,c,tau_at=cut,log=True)
    print(json.dumps([n,t1,what,round(v,4) if v is not None else None,it]))

if __name__=='__main__':
    single(int(sys.argv[1]),float(sys.argv[2]),sys.argv[3])
