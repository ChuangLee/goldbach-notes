"""Run the R5 driver against a sparse implementation of W5, writing stdout only."""
import math
import sys
import runpy
import time
import tempfile
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent
R5=HERE.parents[1]/'x/rev/gen/R5'
sys.path[:0]=[str(HERE.parent/'M12'),str(HERE.parent/'M11'),str(R5)]
from grid import Grid,nonempty
from interior import group
from border import budget_cap
from ledger_lp import primal
import c5


def stack(rows):
    return sp.vstack([t[0] for t in rows],format='csr')


class Family:
    def __init__(self,g):
        self.grid=g
        self.S=g.s

    def rows(self,A):
        g=self.grid
        a=A[:,g.comp].tocsr()
        prime=A[:,~g.comp].sum(axis=1).A1
        tol=np.sqrt(A.multiply(A).sum(axis=1).A1)
        return [(a[i],float(prime[i]),float(tol[i])) for i in range(a.shape[0])]

    def fam(self,name,w,arg=None):
        return self.rows(self.grid.family(name))


class Sparse(c5.W5):
    def __init__(self,N):
        self.N=N
        g=self.g=Grid(N)
        self.s=Family(g)
        self.w=g.c
        self.c=g.comp
        self.m=g.m
        self.mc=self.m[self.c]
        self.n=len(self.mc)
        self.col=np.arange(self.n)
        self.npc=len(g.m)
        self.npr=self.npc-self.n
        self.G1=math.sqrt(N)*math.log(N)/(8*math.pi)
        self.OmA,self.mfA,self.lamA,self.pA=(g.c[k] for k in ('Om','mf','lam','p'))
        self.Om,self.mf,self.lam,self.p=(x[self.c] for x in (self.OmA,self.mfA,self.lamA,self.pA))
        self.I5=self.s.rows(g.base)
        self.dI=g.ds.tolist()
        self.twists=self.s.rows(g.twist(.5))
        self.last={}
        self.dead={}
        self.mode=sys.argv[2] if len(sys.argv)>2 else ''

    def T(self,th):
        return self.twists[:(int(self.N**th)+1)//2] if th>0 else []

    def vec(self,v):
        return np.asarray(v,float)

    def solve(self,Irows,eps=None,fixed=(),scaled=(),hard=(),obj='cap',capmax=None,lin=None,per=None):
        tic=time.monotonic()
        E=len(Irows)
        F=len(fixed)
        S=len(scaled)
        need_dual=False
        if obj=='cap' and self.mode=='t5':
            ids=frozenset(id(t[0]) for t in fixed)
            if any(m<=ids for m in self.dead.get(eps,[])):
                return None
            need_dual=(eps,ids) in self.last
            self.last[eps,ids]=1
        rows=[*Irows,*fixed,*scaled]
        A=stack(rows)
        r=np.array([t[2] for t in rows],float)
        r[:E]=self.G1 if per is None else per
        b=np.array([t[1] for t in rows])+A.sum(axis=1).A1
        sig=A
        if hard or lin is not None:
            tags=[t[0] for t in hard]+([lin] if lin is not None else [])
            extra=[np.unique(t,return_inverse=True)[1].ravel().astype(float) for t in tags]
            sig=sp.vstack([A,sp.csr_matrix(np.stack(extra))],format='csr')
        _,counts,i=group(sig)
        first=np.unique(i,return_index=True)[1]
        a=A[:,first]
        out=None
        if obj=='cap' and not need_dual and eps is not None and np.min(r)>1.e-6:
            try:
                val,mass,it=budget_cap(a,b,r,counts,E,0,eps*self.npc,tol=3.e-10,limit=155)
                if mass is None:
                    if self.mode=='t5':
                        self.dead.setdefault(eps,[]).append(ids)
                    return None
                err=np.abs(a@mass-b)
                if max(err-r)<1.e-3 and err[:E].sum()<=eps*self.npc+1.e-3:
                    out=dict(val=val,cap=val,x=(mass/counts)[i]-1)
            except (RuntimeError,np.linalg.LinAlgError):
                pass
        if out is None and self.mode=='ledger' and r.min()>1.e-6:
            val,mass=primal(a,b,r,counts,E,eps*self.npc)
            if mass is None:
                return None
            out=dict(val=val,cap=val,x=(mass/counts)[i]-1)
        if out is None:
            out=self.program(a,b,r,counts,i,first,E,F,S,eps,obj,capmax,hard,lin)
        print(obj,eps,E,F,S,len(counts),None if out is None else round(out['val'],6),
              round(time.monotonic()-tic,2),file=sys.stderr,flush=True)
        return out

    def program(self,a,b,r,counts,i,first,E,F,S,eps,obj,capmax,hard,lin):
        # The last scalar is z=1/(1+B*) for cap, sigma for sig, 0 for lin.
        k=a.shape[1]
        cap=obj=='cap'
        blocks=[]
        rhs=[]
        tags=[]
        def add(name,M,slack,col,h):
            blocks.append([M,slack,np.asarray(col).reshape(-1,1)])
            rhs.append(np.atleast_1d(h))
            tags.append((name,M.shape[0]))
        def zero(n,m):
            return sp.csr_matrix((n,m))
        eye=sp.eye(E,format='csr')
        for sign,tag in [(1,'+'),(-1,'-')]:
            v=sign*b[:E]
            add('I'+tag,sign*a[:E],-eye,-v if cap else np.zeros(E),np.zeros(E) if cap else v)
        if cap:
            add('G',zero(E,k),eye,-r[:E],np.zeros(E))
        if eps is not None:
            add('bv',zero(1,k),np.ones((1,E)),-eps*self.npc if cap else 0,0 if cap else eps*self.npc)
        for side,offset,num in [('F',E,F),('S',E+F,S)]:
            if not num:
                continue
            sl=slice(offset,offset+num)
            for sign,tag in [(1,'+'),(-1,'-')]:
                h=sign*b[sl]+(r[sl] if side=='F' else 0)
                col=-h if cap else (-r[sl] if side=='S' else np.zeros(num))
                add(side+tag,sign*a[sl],zero(num,E),col,np.zeros(num) if cap else h)
        for g,h in hard:
            assert not cap
            add('H',sp.csr_matrix(g[first]),zero(1,E),0,h+g.sum())
        cost=np.zeros(k+E+1)
        upper=np.full(k+E+1,np.inf)
        if cap:
            upper[:k]=counts
            upper[-1]=1
            cost[-1]=-1
        else:
            upper[k:k+E]=r[:E]
            if capmax is not None:
                upper[:k]=(capmax+1)*counts
            if obj=='sig':
                cost[-1]=1
            else:
                cost[:k]=lin[first]
                upper[-1]=0.
        mat=sp.bmat(blocks,format='csc')
        opt=dict(time_limit=210,ipm_optimality_tolerance=1.e-10)
        res=linprog(cost,A_ub=mat,b_ub=np.concatenate(rhs),
                    bounds=np.column_stack([np.zeros(len(cost)),upper]),method='highs-ipm',options=opt)
        if res.status==2:
            return None
        if not res.success:
            raise RuntimeError(res.message)
        z=res.x[-1] if cap else 1.
        if z<1.e-10:
            return None
        x=(res.x[:k]/(counts*z))[i]-1
        val=1/z-1 if cap else (res.fun if obj=='sig' else float(lin@x))
        du={}
        j=0
        for name,num in tags:
            du.setdefault(name,[]).append(res.ineqlin.marginals[j:j+num]/z)
            j+=num
        return dict(val=val,x=x,E=res.x[k:k+E]/z,cap=val if cap else max(0.,x.max()),
                    sig=res.x[-1] if obj=='sig' else 1.,du=du)


def main():
    n=int(sys.argv[1])
    x=1/math.log(n)
    ep={'a':.1,'b':.03,'c':x,'d':x*x}
    ids=sys.argv[3] if len(sys.argv)>3 else 'abcd'
    with tempfile.TemporaryDirectory() as path:
        c5.H=path
        c5.W5=Sparse
        sys.argv=[str(R5/'near.py'),str(n),sys.argv[2],','.join(str(ep[i]) for i in ids)]
        runpy.run_path(sys.argv[0],run_name='__main__')


if __name__=='__main__':
    main()
