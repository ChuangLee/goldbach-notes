"""Two-border Newton solve for L1 + per-row caps. Only the sparse normal
matrix of the measurement rows needs a factorization. Border 1 is the scale,
border 2 the budget multiplier. The absolute-value epigraph stays local."""
import sys
import time
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from factor import factor

from interior import matrix,step


def budget_cap(a,b,r,c,E,H,budget,log=False,tol=2e-9,limit=145):
    m,n=a.shape
    tic=time.monotonic()
    scale=np.maximum(1.,np.sqrt(np.abs(b)))
    scale[E:]=np.maximum(1.,r[E:])
    a=a.multiply((1./scale)[:,None]).tocsc()
    a.sum_duplicates()
    a.sort_indices()
    assert a.indptr.dtype==np.int32 and a.data.dtype==np.float64
    b=b/scale
    r=r/scale
    g=r[:E]
    w=scale[:E]/np.sqrt(budget)
    B=np.sqrt(budget)
    C=np.stack([-b,b])
    C[:,E:]+=r[E:]
    h=np.zeros(2*m+E+1)
    if H:
        C[:,-H:]=0.
        h[m-H:m]=1-a[-H:].minimum(0)@c

    def G(x,u):
        t=a@x[:-1]
        rows=np.stack([t,-t])+C*x[-1]
        rows[:,:E]+=u
        return np.r_[rows.ravel(),g*x[-1]-u,B*x[-1]-w@u]

    def GT(y):
        v=y[:2*m].reshape(2,m)
        f=y[2*m:-1]
        return (np.r_[a.T@(v[0]-v[1]),(C*v).sum()+g@f+B*y[-1]],
                v[0,:E]+v[1,:E]-f-w*y[-1])

    up=np.r_[c,1.]
    x=up*.5
    u=np.minimum(.25*g,B/(4*E*w))
    l=1/x
    q=up-x
    j=1/q
    s=np.maximum(1.,G(x,u)+h)
    y=1./s
    obj=np.r_[np.zeros(n),-1024.]
    reg=1.e-7
    if m>1550:
        perm=np.argsort(np.bincount(a.indices,minlength=m),kind='stable')
        back=np.argsort(perm)
        ap=a[perm].tocsc()
        ap.sort_indices()
    for it in range(limit):
        rp=G(x,u)+h-s
        rx,ku=GT(y)
        rd=obj-rx-l+j
        gap=x@l+q@j+s@y
        mu=gap/(2*len(x)+len(y))
        err=max(abs(rp).max(),abs(rd).max(),abs(ku).max())
        if log:
            print(it,round(x[-1],10),'%.2g %.2g %.2fs'%(gap,err,time.monotonic()-tic),file=sys.stderr,flush=True)
        if gap<tol*(1+1024*x[-1]) and err<2e-6:
            if x[-1]<1.e-10:
                return None,None,it
            return 1/x[-1]-1,x[:-1]/x[-1],it
        if not np.isfinite(gap) or gap<1.e-18:
            break
        Hx=l/x+j/q+1.e-6
        d=1/Hx[:-1]
        R=y/(s+reg*y)
        r0,r1=R[:2*m].reshape(2,m)
        r2=R[2*m:-1]
        S=r0+r1
        v=r0/S
        z=r1/S
        cross=r0*z
        # Local rows contain +/- (A dx - b dz) + du and g dz - du.
        # Eliminate du, leaving one multiplier difference per measurement.
        L=S[:E]
        D=L+r2
        beta=(r0[:E]-r1[:E])/D
        theta=4*cross[:E]+r2
        F=S.copy()
        F[:E]=L*theta/D
        e=v*C[0]-z*C[1]
        e[:E]=-b[:E]+beta*r2*g/F[:E]
        aux=np.zeros(m)
        aux[:E]=beta*w/F[:E]
        comb=C[0]+C[1]
        zz=Hx[-1]+(cross*comb**2).sum()+(g*g*r2*4*cross[:E]/theta).sum()
        zy=B-w@(g*r2/theta)
        yy=1/R[-1]+(w*w/theta).sum()
        if m>1550:
            Q=(ap.multiply(d)@ap.T).tocsc()
            Q.setdiag(Q.diagonal()+1/F[perm])
            lu=factor(Q)
            def inverse(t):
                return lu.solve(t[perm])[back]
        else:
            Q=matrix(a,d,1/F)
            norm=1/np.sqrt(Q.diagonal())
            Q*=norm
            Q*=norm[:,None]
            chol=cho_factor(Q,lower=True,overwrite_a=True,check_finite=False)
            def inverse(t):
                return norm*cho_solve(chol,norm*t,check_finite=False)
        ed=inverse(e)
        ad=inverse(aux)
        aa=zz+e@ed
        ab=zy+e@ad
        bb=yy-aux@ad
        det=aa*bb+ab**2

        def direction(bl,bj,bs):
            k=-rd+bl/x-bj/q
            t=bs/(s+reg*y)-R*rp
            t0,t1=t[:2*m].reshape(2,m)
            t2=t[2*m:-1]
            tu=(ku+t0[:E]+t1[:E]-t2)/D
            P=t0-t1
            P[:E]-=(r0[:E]-r1[:E])*tu
            base=inverse(P/F-a@(d*k[:-1]))
            uz=k[-1]+comb@(z*t0+v*t1)+g@(t2+r2*tu)-(e[:E]+b[:E])@P[:E]+e@base
            uy=t[-1]/R[-1]+w@tu+aux@(base-P)
            dz=(bb*uz+ab*uy)/det
            dy3=(aa*uy-ab*uz)/det
            diff=base-ed*dz+ad*dy3
            dx=np.r_[d*(k[:-1]+a.T@diff),dz]
            du=tu+beta*(diff[:E]-P[:E])/F[:E]+(g*r2*dz-w*dy3)/theta
            mean=z*t0+v*t1-cross*comb*dz
            mean[:E]-=2*cross[:E]*du
            dy0=mean+v*diff
            dy1=mean-z*diff
            dy2=ku+dy0[:E]+dy1[:E]-w*dy3
            dy=np.r_[dy0,dy1,dy2,dy3]
            dl=(bl-l*dx)/x
            dj=(bj+j*dx)/q
            ds=np.where(y>s,(bs-s*dy)/y,G(dx,du)+rp+reg*dy)
            pp=min(step(x,dx),step(q,-dx),step(s,ds))
            dd=min(step(l,dl),step(j,dj),step(y,dy))
            return dx,du,ds,dl,dj,dy,pp,dd
        dx,du,ds,dl,dj,dy,pp,dd=direction(-x*l,-q*j,-s*y)
        pred=(x+pp*dx)@(l+dd*dl)+(q-pp*dx)@(j+dd*dj)+(s+pp*ds)@(y+dd*dy)
        cent=min(1.,max(0.,pred/gap))**3*mu
        dx,du,ds,dl,dj,dy,pp,dd=direction(cent-x*l-dx*dl,cent-q*j+dx*dj,cent-s*y-ds*dy)
        if min(pp,dd)<.02:
            cent=.2*mu
            dx,du,ds,dl,dj,dy,pp,dd=direction(cent-x*l,cent-q*j,cent-s*y)
        pp*=.995
        dd*=.995
        x+=pp*dx
        q-=pp*dx
        u+=pp*du
        s+=pp*ds
        y+=dd*dy
        l+=dd*dl
        j+=dd*dj
    raise RuntimeError(('budget',it,x[-1],gap,err))
