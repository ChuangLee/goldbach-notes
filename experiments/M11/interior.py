"""Box LP with two inequalities per measurement and a single shared parameter.
Compress the Newton equation to one row per measurement plus one border.
"""
import ctypes
import os
import sys
import time

import numpy as np
from scipy.linalg import cho_factor,cho_solve,LinAlgError
from scipy import sparse as sp

def native():
    path=os.environ.get('M11_GRAM')
    if path:
        g=ctypes.CDLL(path).gram
        g.restype=None
        g.argtypes=[ctypes.c_int,ctypes.c_int]+[ctypes.c_void_p]*5
        return g

KERNEL=native()


def matrix(a,d,diag):
    if KERNEL:
        n,m=a.shape[1],a.shape[0]
        out=np.zeros((m,m),order='F')
        KERNEL(n,m,*(v.ctypes.data for v in (a.indptr,a.indices,a.data,d,out)))
    else:
        out=(a.multiply(d)@a.T).toarray(order='F')
    out.flat[::len(diag)+1]+=diag
    return out


def group(a):
    rng=np.random.default_rng(11)
    k=rng.integers(1,1<<39,a.shape[0])
    _,idx,inv,count=np.unique(np.asarray(a.T@k,np.int64),return_index=True,
                             return_counts=True,return_inverse=True)
    inv=inv.ravel()
    g=a[:,idx]
    assert (g[:,inv]!=a).nnz==0
    return g,count.astype(float),inv


def step(x,delta):
    return -1./min(-1.,float((delta/x).min()))


def box(a,cap,C,h,max_z,obj,log=False,limit=650,tol=2e-8):
    # Minimize obj*z, 0<x<cap, 0<z<max_z,
    # s = (+Ax, -Ax) + C z + h > 0.
    a=a.tocsc()
    a.sum_duplicates()
    a.sort_indices()
    assert a.indptr.dtype==np.int32 and a.data.dtype==np.float64
    t0=time.monotonic()
    n,m=a.shape[1],a.shape[0]
    up=np.r_[cap,max_z]
    c=np.r_[np.zeros(n),float(obj)]
    x=up*.5
    y=up-x
    l=1/x
    u=1/y
    def G(v):
        w=a@v[:-1]
        return np.stack([w,-w])+C*v[-1]
    def GT(v):
        return np.r_[a.T@(v[0]-v[1]),(C*v).sum()]
    s=np.maximum(1.,G(x)+h)
    z=1./s
    for it in range(limit):
        rp=G(x)+h-s
        rd=c-GT(z)-l+u
        gap=x@l+y@u+(s*z).sum()
        mu=gap/(2*(n+m+1))
        err=max(abs(rp).max(),abs(rd).max())
        if log:
            print(it,round(x[-1],10),'%.2g %.2g %.2fs'%(gap,err,time.monotonic()-t0),file=sys.stderr,flush=True)
        if err<2e-6 and gap<tol*(1+abs(obj*x[-1])):
            return x,it,gap
        H=l/x+u/y+1e-6
        d=1/H[:-1]
        r=z/(s+1e-7*z)
        rsum=r[0]+r[1]
        v=r[0]/rsum
        w=r[1]/rsum
        e=v*C[0]-w*C[1]
        comb=C[0]+C[1]
        zz=H[-1]+(comb**2*r[0]*w).sum()
        if m>3300:
            from scipy.sparse.linalg import splu
            if it==0:
                order=np.argsort(np.bincount(a.indices,minlength=m),kind='stable')
                back=np.argsort(order)
                az=a[order].tocsc()
                az.sort_indices()
            Q=(az.multiply(d)@az.T).tocsc()
            Q.setdiag(Q.diagonal()+1/rsum[order])
            lu=splu(Q,permc_spec='NATURAL',diag_pivot_thresh=0,
                    options=dict(SymmetricMode=True,Equil=False))
            def inverse(q):
                return lu.solve(q[order])[back]
        else:
            Q=matrix(a,d,1/rsum)
            scale=1/np.sqrt(Q.diagonal())
            Q*=scale
            Q*=scale[:,None]
            try:
                chol=cho_factor(Q,lower=True,overwrite_a=True,check_finite=False)
            except LinAlgError:
                Q=matrix(a,d,1/rsum)
                Q*=scale
                Q*=scale[:,None]
                Q.flat[::m+1]+=1e-9
                chol=cho_factor(Q,lower=True,overwrite_a=True,check_finite=False)

            def inverse(q):
                return scale*cho_solve(chol,scale*q,check_finite=False)
        border=inverse(e)
        den=zz+e@border
        def direction(bl,bu,bs):
            k=-rd+bl/x-bu/y
            t=bs/(s+1e-7*z)-r*rp
            rhs=(t[0]-t[1])/rsum-a@(d*k[:-1])
            b=inverse(rhs)
            dt=(k[-1]+(comb*(w*t[0]+v*t[1])).sum()+e@b)/den
            diff=b-dt*border
            dx=np.r_[d*(k[:-1]+a.T@diff),dt]
            dl=(bl-l*dx)/x
            du=(bu+u*dx)/y
            # Back-substitute the already computed multiplier difference.
            mean=w*t[0]+v*t[1]-r[0]*w*comb*dt
            dz=np.stack([mean+v*diff,mean-w*diff])
            ds=np.where(z>s,(bs-s*dz)/z,G(dx)+rp+1e-7*dz)
            pp=min(step(x,dx),step(y,-dx),step(s,ds))
            dd=min(step(l,dl),step(u,du),step(z,dz))
            return dx,ds,dl,du,dz,pp,dd
        dx,ds,dl,du,dz,pp,dd=direction(-l*x,-u*y,-s*z)
        pred=(x+pp*dx)@(l+dd*dl)+(y-pp*dx)@(u+dd*du)+((s+pp*ds)*(z+dd*dz)).sum()
        cent=min(1.,max(0.,pred/gap))**3*mu
        dx,ds,dl,du,dz,pp,dd=direction(cent-l*x-dx*dl,cent-u*y+dx*du,cent-s*z-ds*dz)
        if min(pp,dd)<.02:
            cent=.2*mu
            dx,ds,dl,du,dz,pp,dd=direction(cent-l*x,cent-u*y,cent-s*z)
        pp*=.995
        dd*=.995
        x+=pp*dx
        y-=pp*dx
        s+=pp*ds
        l+=dd*dl
        u+=dd*du
        z+=dd*dz
    raise RuntimeError(('stalled',x[-1],gap,err))


def price(a,b,rad,counts,log=False,tau_at=None,**kw):
    scale=np.maximum(rad,1.)
    a=a.multiply((1/scale)[:,None])
    b=b/scale
    r=rad/scale
    if tau_at is None:
        C=np.stack([r-b,r+b])
        x,it,gap=box(a,counts,C,np.zeros_like(C),1.,-1024.,log,**kw)
        if x[-1]<1e-10:
            return None,None,it
        val=1/x[-1]-1
        weight=x[:-1]/x[-1]
        delta=np.abs(a@weight-b)-r
    else:
        C=np.stack([r,r])
        C[:,:tau_at]=0.
        h=np.stack([-b,b])
        h[:,:tau_at]+=r[:tau_at]
        x,it,gap=box(a,counts*2,C,h,np.sqrt(counts.sum()*2)+1.,1024.,log,**kw)
        val=x[-1]
        weight=x[:-1]
        delta=np.abs(a@weight-b)-np.r_[r[:tau_at],r[tau_at:]*val]
    if delta.max()>1e-4:
        raise RuntimeError(('residual',delta.max()))
    return max(0.,val),weight,it
