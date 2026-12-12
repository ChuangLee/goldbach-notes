"""Projection onto a union of boxes, coupled to a projection on data rows."""
import os
import ctypes
import time
from functools import lru_cache

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.optimize import linprog
from band import Band

@lru_cache(maxsize=1)
def library():
    project=ctypes.CDLL(os.environ['FOLD_LIB']).project
    project.argtypes=[ctypes.c_int,ctypes.c_double]+[ctypes.c_void_p]*4
    project.restype=None
    return project


class Fold:
    def __init__(self,b,k):
        self.b=b
        self.k=k
        loop,self.u,self.v=b.graph(k)
        self.loop=loop
        high=2*b.P>b.N
        x=np.where(high,b.N-b.P,b.P+k-1)
        ids=np.flatnonzero(~loop)
        j=ids[np.argsort(x[ids],kind='stable')].astype(np.int32)
        back=np.searchsorted(x[j],x[j]-k,side='right')
        self.order=j
        self.back=np.where(high[j],~back,back).astype(np.int32)

    def proj(self,a,cap):
        out=np.zeros(self.b.n)
        assert a.flags.c_contiguous and a.dtype==np.float64 and a.shape==out.shape
        library()(len(self.order),cap,self.order.ctypes.data,self.back.ctypes.data,
                  a.ctypes.data,out.ctypes.data)
        return out

    def check(self,x):
        assert x.min()>=-1e-7 and x[self.loop].max(initial=0)<1e-7
        assert (x[self.u]*x[self.v]).max(initial=0)<1e-7


def polish(b,S,cap,D='A'):
    sig=b.tol(D,1)
    A=b.M[:,S]
    L=sp.vstack([A,-A])
    data=sp.hstack([L,-np.tile(sig,2)[:,None]],format='csc')
    r=linprog(np.r_[np.zeros(A.shape[1]),1.],A_ub=data,b_ub=np.r_[b.cnt,-b.cnt],
              bounds=[(0,cap)]*A.shape[1]+[(0,None)],method='highs-ipm')
    if not r.success:
        raise RuntimeError(r.message)
    x=np.zeros(b.n)
    x[S]=r.x[:-1]
    return r.fun,x


class Tape:
    def __init__(self,b,weight=1.,D='A'):
        self.b=b
        self.w=weight
        scale=weight/b.tol(D,1)
        self.M=M=b.M.multiply(scale[:,None]).tocsr()
        self.T=M.T.tocsr()
        self.c=b.cnt*scale
        self.thin=M.shape[0]<M.shape[1]
        X=(M@self.T if self.thin else self.T@M).toarray()
        X.flat[::len(X)+1]+=1.
        self.inv=la.cho_factor(X)

    def evolve(self,g,cap,tau,seed,steps,relax=1.,init=None,quiet=False,word=None):
        rng=np.random.default_rng(seed)
        tic=time.monotonic()
        a=np.ones(g.b.n) if init is None else init.copy()
        a+=rng.standard_normal(g.b.n)*.15
        v=self.c.copy()
        best=float('inf')
        lo,hi=self.c-self.w*tau,self.c+self.w*tau
        for it in range(steps):
            if word is not None and it%word[0]==0:
                relax,target=word[1][(it//word[0])%len(word[1])]
                lo,hi=self.c-self.w*target,self.c+self.w*target
            x=g.proj(a,cap)
            y=np.clip(v,lo,hi)
            rhs=2*x-a+self.T@(2*y-v)
            if self.thin:
                r=rhs-self.T@la.cho_solve(self.inv,self.M@rhs,check_finite=False)
            else:
                r=la.cho_solve(self.inv,rhs,check_finite=False)
            z=self.M@r
            a+=relax*(r-x)
            v+=relax*(z-y)
            if it%5==0:
                e=np.abs(self.M@x-self.c)/self.w
                p=np.maximum(e-tau,0)
                score=p@p
                if score<best:
                    best=score
                    keep=x
                    when=it
                    if not quiet and (it<10 or it>=100):
                        print('hit',it,round(score,6),round(e.max(),5),int((p>0).sum()),round(time.monotonic()-tic,2),file=sys.stderr)
                    if best<1e-16:
                        break
        g.check(keep)
        return keep,best,when


if __name__=='__main__':
    import json
    import sys
    N,k,cap,tau,w,alpha,steps,seed,path=sys.argv[1:]
    b=Band(int(N))
    g=Fold(b,int(k))
    t=Tape(b,float(w))
    x,val,when=t.evolve(g,float(cap),float(tau),int(seed),int(steps),float(alpha))
    s,h=polish(b,x>0,float(cap))
    g.check(h)
    np.save(path,h)
    print(json.dumps(dict(N=b.N,k=g.k,cap=float(cap),tau=float(tau),weight=float(w),
                          alpha=float(alpha),seed=int(seed),score=val,when=when,polished=s)))
