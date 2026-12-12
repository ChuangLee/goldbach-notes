"""Unscaled cap fallback. Nonnegative mass y, y_j <= count_j * (1+B)."""
import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog


def primal(a,b,r,c,E,budget):
    k=len(c)
    Z=sp.csr_matrix
    eye=sp.eye(E)
    z=Z((E,1))
    M=sp.bmat([[a[:E],-eye,z],[-a[:E],-eye,z],
        [Z((1,k)),np.ones((1,E)),Z((1,1))],
        [a[E:],Z((len(b)-E,E)),Z((len(b)-E,1))],
        [-a[E:],Z((len(b)-E,E)),Z((len(b)-E,1))],
        [sp.eye(k),Z((k,E)),-c[:,None]]],format='csc')
    rhs=np.r_[b[:E],-b[:E],budget,b[E:]+r[E:],r[E:]-b[E:],c]
    upper=np.r_[np.full(k,np.inf),r[:E],np.inf]
    for method in ('highs-ipm','highs-ds'):
        res=linprog(np.r_[np.zeros(k+E),1.],A_ub=M,b_ub=rhs,
                    bounds=np.stack([np.zeros(len(upper)),upper],axis=1),
                    method=method,options=dict(time_limit=100))
        if res.success:
            return res.fun,res.x[:k]
        if res.status==2:
            return None,None
    raise RuntimeError(res.message)
