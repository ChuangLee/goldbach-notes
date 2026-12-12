"""Collapse a set of local responses to the (signed) pressure on each port."""
import sys
import json
import math
import time

import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog
from engine import World,group,data,price,rnd,HERE
from border import budget_cap


def ports(w,gate,shuffle=False):
    c=w.g.c
    om=c['Om']
    low=c['mf']<=gate
    if shuffle:
        rng=np.random.default_rng(12)
        for j in range(2,7):
            low[om==j]=rng.permutation(low[om==j])
    return sp.csr_matrix(np.array([1.*((om==j)&(low==b)) for b in (False,True) for j in range(2,7)]))


def quiet(w,P):
    g=w.g
    a,b,r=data(g,g.base)
    a,c,i=group(a)
    v,x,it=price(a,b,np.full_like(b,w.G),c,tol=1e-10)
    return np.asarray(P[:,g.comp]@((x/c)[i]-1)).ravel()


def train(w,P,locked=()):
    g=w.g
    a,b,r=data(g,sp.vstack([g.base,g.twist(1e-9),P],format='csr'))
    r[:g.base.shape[0]]=w.G
    a,c,_=group(a)
    k=P.shape[0]
    col=np.zeros(len(b))
    col[-k:]=-r[-k:]
    r[-k:]=0.
    cols=np.zeros((len(b),len(locked)))
    if len(locked):
        cols[-k:,:]=np.array(locked).T
    M=sp.hstack([a,cols])
    mat=sp.hstack([sp.vstack([M,-M]),np.tile(col,2)[:,None]],format='csc')
    sol=linprog(np.r_[np.zeros(M.shape[1]),1.],A_ub=mat,b_ub=np.r_[b+r,-b+r],method='highs-ipm',
                bounds=[(0,None)]*len(c)+[(None,None)]*len(locked)+[(0,None)])
    if not sol.success:
        raise RuntimeError(sol.message)
    u,v=np.split(sol.ineqlin.marginals,2)
    p=(u-v)[-k:]
    return sol.fun,p/np.max(abs(p)) if sol.fun>1e-8 else np.zeros(k)


def readout(w,P,code,T=True,eps=None):
    g=w.g
    parts=[g.base]
    if T:
        parts.append(g.twist(1e-9))
    if code is not None:
        parts.append(sp.csr_matrix(code[None,:])@P)
    a,b,r=data(g,sp.vstack(parts,format='csr'))
    e=g.base.shape[0]
    r[:e]=w.G
    a,c,_=group(a)
    if eps is None:
        return rnd(price(a,b,r,c,tol=2e-9)[0])
    return rnd(budget_cap(a,b,r,c,e,0,eps*w.size)[0])


if __name__=='__main__':
    w=World(int(sys.argv[1]))
    for gate in map(int,sys.argv[2:]):
        P=ports(w,gate)
        tau,p=train(w,P,[quiet(w,P)])
        print(json.dumps([gate,tau,p.round(6).tolist()]),flush=True)
