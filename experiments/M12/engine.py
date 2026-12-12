"""Sparse R4. One column per distinct response, one scale for cap and budgets."""
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'M11'))
from grid import Grid,data,ROOT,nonempty
from interior import group,price

sys.path.append(str(ROOT/'x/rev/gen/R4'))
from common import leaves

def rnd(v):
    return None if v is None else round(float(v),4)


class World:
    def __init__(self,n):
        g=self.g=Grid(n,.7)
        self.n=n
        self.size=len(g.m)
        self.G=math.sqrt(n)*math.log(n)/(8*math.pi)
        g.S=g.s
        self.hard={key:sp.csr_matrix(vec) for key,(vec,_) in leaves(g,g.c).items()}
        self.mats={'I3':g.family('I3')}
        self.mats.update({k:g.family(k) for k in ('CNT2','CNT3','CNT4','TAU4')})
        self.cache={}

    def setup(self,level=.5,tri=False,t=0.,extra=(),rel=None,hard=(),kappa=1.):
        g=self.g
        rows=[g.plain(level)]
        if tri:
            rows.append(self.mats['I3'])
        E=sum(f.shape[0] for f in rows)
        if t:
            rows.append(g.twist(t))
        rows.extend(self.mats[k] for k in extra)
        H=len(hard)
        rows.extend(self.hard[k] for k in hard)
        a,b,r=data(g,sp.vstack(rows,format='csr'))
        r[:E]=self.G*kappa
        if rel is not None:
            r[E:]=rel*r[E:]**2
        if H:
            # Exact integer signatures split all hard row values before projection.
            tags=[]
            for row in a[-H:]:
                tags.append(sp.csr_matrix(np.unique(row.toarray().ravel(),return_inverse=True)[1].reshape(1,-1).astype(float)))
            sig=sp.vstack([a[:-H],*tags],format='csr')
            _,c,i=group(sig)
            first=np.unique(i,return_index=True)[1]
            a=a[:,first]
        else:
            a,c,i=group(a)
        return a,b,r,c,E,H,i

    def solve(self,eps=None,**kw):
        key=(eps,tuple(sorted(kw.items())))
        if key not in self.cache:
            start=time.monotonic()
            a,b,r,c,E,H,_=self.setup(**kw)
            v=cap(a,b,r,c,E,H,eps*self.size if eps is not None else None)
            self.cache[key]=v
            print(eps,kw,rnd(v),round(time.monotonic()-start,3),file=sys.stderr,flush=True)
        return self.cache[key]


def linear(a,b,r,c,E,H,budget,seconds=180):
    # Variables y, abs(error) * z, z. y = z times grouped nonnegative mass.
    # The last H rows are hard upper bounds with target zero.
    m=len(b)-H
    if budget is None:
        E=0
    k=len(c)
    def zero(l,w):
        return sp.csr_matrix((l,w))
    blocks=[]
    if E:
        eye=sp.eye(E,format='csr')
        for s in (1,-1):
            blocks.append([s*a[:E],-eye,(-s*b[:E])[:,None]])
        blocks.append([zero(E,k),eye,-r[:E,None]])
        blocks.append([zero(1,k),np.ones((1,E)),np.array([[-budget]])])
    if E<m:
        for s in (1,-1):
            blocks.append([s*a[E:m],zero(m-E,E),(-s*b[E:m]-r[E:m])[:,None]])
    if H:
        blocks.append([a[m:],zero(H,E),zero(H,1)])
    M=sp.bmat(blocks,format='csc')
    upper=np.r_[c,np.full(E,np.inf),1.]
    res=linprog(np.r_[np.zeros(k+E),-1.],A_ub=M,b_ub=np.zeros(M.shape[0]),
                bounds=np.column_stack([np.zeros(len(upper)),upper]),method='highs-ipm',
                options={'time_limit':seconds,'ipm_optimality_tolerance':1e-10})
    if not res.success:
        raise RuntimeError(res.message)
    z=res.x[-1]
    return None if z<=1e-10 else 1/z-1


def cap(a,b,r,c,E,H,budget):
    if budget is not None:
        from border import budget_cap
        if E>2500:
            return budget_cap(a,b,r,c,E,H,budget,limit=280)[0]
        try:
            return linear(a,b,r,c,E,H,budget)
        except RuntimeError:
            return budget_cap(a,b,r,c,E,H,budget,limit=280)[0]
    if H:
        return linear(a,b,r,c,E,H,budget)
    try:
        return price(a,b,r,c,limit=145,tol=2e-10)[0]
    except (np.linalg.LinAlgError,RuntimeError):
        return linear(a,b,r,c,E,H,budget)
