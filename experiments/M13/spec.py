"""R4 spectral search by splitting the sparse linear image and spectral balls."""
import sys
import time
import math
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.linalg as la
from scipy.optimize import linprog

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'M11'))
from grid import Grid,data
from interior import price,group


class Block:
    def __init__(self,g,K,rho,inC,pos):
        n=g.n
        ks=np.arange(K+1,2*K+1)
        ks=ks[ks%2==1]
        self.K=K
        self.shape=(len(ks),n//(K+1)+1)
        rng=np.random.default_rng(5)
        counts=[]
        z=np.zeros(self.shape)
        where=[]
        for i,k in enumerate(ks):
            ell=np.arange(1,n//k+1,2)
            m=k*ell
            z[i,ell]=inC[m]-rho[m]
            where.append((ell,rho[m]))
            ix=pos[m]
            counts.extend((i,int(j),int(h)) for j,h in zip(ell,ix) if h>=0)
        u,v,j=np.array(counts).T
        self.j=j
        self.R=z[:,1::2].copy()
        self.index=u*self.R.shape[1]+v//2
        self.s=self.norm(self.R)
        vals=[]
        for _ in range(20):
            sim=np.zeros_like(z)
            for i,(ell,p) in enumerate(where):
                sim[i,ell]=(rng.random(len(ell))<p)-p
            vals.append(self.norm(sim[:,1::2]))
        self.ref=dict(block=int(K),shape=list(self.shape),entries=len(j),s_real=round(self.s,4),
                      s_rand_med=round(float(np.median(vals)),4),s_rand_max=round(max(vals),4),
                      ratio=round(float(self.s/np.median(vals)),4))

    def matrix(self,x):
        M=self.R.copy()
        M.ravel()[self.index]+=x[self.j]
        return M

    @staticmethod
    def norm(M):
        return math.sqrt(np.linalg.eigvalsh(M@M.T)[-1])

    def ratio(self,x):
        return self.norm(self.matrix(x))/self.s

    def clip(self,M,c):
        vals,U=np.linalg.eigh(M@M.T)
        cap=self.s*c
        active=vals>cap**2
        if not active.any():
            return np.zeros_like(M),0.,0
        sig=np.sqrt(vals[active])
        u=U[:,active]
        # Dual normal is the bundle of violated rank-one supports, weighted by excess.
        y=(u*(1-cap/sig))@(u.T@M)
        return y,float((sig-cap).sum()),int(active.sum())


class Model:
    def __init__(self,n,th):
        self.n=n
        g=Grid(n)
        self.th=th
        m=g.m
        pos=np.full(n+1,-1,np.int32)
        pos[m[g.comp]]=np.arange(g.comp.sum())
        inC=np.zeros(n+1)
        inC[m]=1.
        r=np.ones(n+1)
        for p in g.s['primes']:
            if p>n:
                break
            if p>2 and n%p:
                r[p::p]*=(p-1)/(p-2)
        r[::2]=0
        rho=r*(len(m)/r.sum())
        self.blocks=[Block(g,int(round(n**.5))//k,rho,inC,pos) for k in (2,4,8)]
        a,b,rad=data(g,sp.vstack([g.base,g.twist(th)],format='csr'))
        M,c,i=group(a)
        self.B0,w,_=price(M,b,rad,c,tol=2e-10)
        self.x0=(w/c)[i]-1
        self.A=a.multiply((1/rad)[:,None]).tocsr()
        self.classes=i
        self.compact=M.multiply((1/rad)[:,None]).tocsr()
        self.b=(b-a.sum(axis=1).A1)/rad
        self.counts=np.ones(len(self.x0))
        for B in self.blocks:
            self.counts+=np.bincount(B.j,minlength=len(self.x0))
        self.diag=1/self.counts

    def adj(self,ys):
        return sum(np.bincount(B.j,weights=y.ravel()[B.index],minlength=len(self.x0))
                   for B,y in zip(self.blocks,ys))

    def separate(self,y,cost):
        # Minimum of the aggregate spectral cut over the unbounded mass LP.
        # With no upper envelope, only the cheapest column of each class matters.
        a=self.compact
        f=np.full(a.shape[1],np.inf)
        np.minimum.at(f,self.classes,y)
        b=self.b+self.A.sum(axis=1).A1
        r=linprog(f,A_ub=sp.vstack([a,-a]),b_ub=np.r_[b+1,1-b],method='highs-ipm')
        if not r.success:
            raise RuntimeError(r.message)
        return float(r.fun-y.sum()-cost)

    def solve(self,c,iterations=4000,step=100.,weight=6.,log=200,initial=None):
        x=self.x0 if initial is None else initial
        A=self.A
        AT=A.T
        d=self.diag
        Q=(A.multiply(d)@AT).toarray()
        Q.flat[::len(Q)+1]+=1/weight**2
        f=la.cho_factor(Q)
        t0=time.monotonic()
        u=x.copy()
        v=A@x
        Z=[B.matrix(x) for B in self.blocks]
        best=self.B0
        ncuts=0
        status='maxit'
        margin=None
        top3=0
        for it in range(1,iterations+1):
            pos=np.sort(u[u>0])[::-1]
            t=max(0.,float(np.max((pos.cumsum()-step)/np.arange(1,len(pos)+1)))) if len(pos) else 0.
            a=np.clip(u,-1.,t)
            b=np.clip(v,self.b-1,self.b+1)
            normals=[B.clip(M,c) for B,M in zip(self.blocks,Z)]
            Y=[q[0] for q in normals]
            ncuts+=sum(q[2] for q in normals)
            top3+=sum(min(3,q[2]) for q in normals)
            yD=weight**2*(v-b)
            yC=self.adj(Y)
            xx=(2*a-u+self.adj([M-B.R for M,B in zip(Z,self.blocks)])-2*yC)*d
            dx=la.cho_solve(f,2*b-v-A@xx,check_finite=False)
            x=xx+d*(AT@dx)
            ax=A@x
            if it%log==0 or it==iterations:
                dual=-AT@yD-yC
                cost=-(yD@self.b+np.abs(yD).sum())
                limit=sum(c*B.s*tr-float((y*B.R).sum()) for B,(y,tr,_) in zip(self.blocks,normals))
                cost-=limit
                cost+=np.minimum(dual,0).sum()
                lower=cost/max(1.e-14,np.maximum(dual,0).sum())
                best=max(best,lower)
                ratios=[B.ratio(a) for B in self.blocks]
                err=max(0.,float(np.abs(A@a-self.b).max()-1))
                print(it,round(t,6),round(float(best),6),round(err,6),[round(z,5) for z in ratios],round(time.monotonic()-t0,2),
                      file=sys.stderr,flush=True)
                if (err>.003 or max(ratios)>1.002*c) and (it in (1000,4000,16000) or it==iterations):
                    margin=self.separate(yC,limit)
                    print('cut',it,margin,file=sys.stderr,flush=True)
                    if margin>1.e-5:
                        status='dead'
                        break
                tol=1.e-9 if t>100 else .00005
                if err<tol and max(ratios)<=1.0002*c and abs(t-best)<=.00025*max(t,.5):
                    status='ok'
                    break
            alpha=1.7
            u+=alpha*(x-a)
            v+=alpha*(ax-b)
            for B,M,y in zip(self.blocks,Z,Y):
                M+=alpha*(B.matrix(x)+y-M)
        self.normals=Y
        return a,dict(t=t,lower=float(best),it=it,err=err,norms=ratios,cuts=ncuts,
                      top3=top3,status=status,margin=margin)
