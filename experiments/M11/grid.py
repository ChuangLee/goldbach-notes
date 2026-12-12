"""Sparse R3 measurements on the full complement set, in lib.ctx order."""
from pathlib import Path
import sys
import numpy as np
from scipy import sparse as sp

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'x/rev/pred'))
import lib


class Grid:
    def __init__(self,n,level=.5):
        self.n=n
        self.s=lib.sieve(n)
        self.c=c=lib.ctx(n,'real')
        self.m=m=c['m']
        self.comp=~c['isp']
        self.pos=np.full(n+1,-1,np.int32)
        self.pos[m]=np.arange(len(m))
        self.ds=np.arange(1,int(n**level)+1,2)
        rows=[self.hits(d) for d in self.ds]
        cols=np.concatenate(rows)
        self.full=sp.csr_matrix((np.ones(len(cols)),cols,np.r_[0,np.cumsum(list(map(len,rows)))]),
                                shape=(len(rows),len(m)))
        self.base=self.plain(.5)
        self.empty=self.base[:0]

    def hits(self,d):
        v=self.pos[d::2*d]
        return v[v>=0]

    def plain(self,t):
        return self.full[:(int(self.n**t)+1)//2]

    def twist(self,t):
        if not t:
            return self.empty
        a=self.plain(t)
        return a.multiply(self.c['lam']).multiply(self.s['lam'][self.ds[:a.shape[0]],None]).tocsr()

    def family(self,key):
        c=self.c
        if key=='base':
            return self.empty
        if key.startswith('I.'):
            return self.plain(float(key[1:]))[len(self.base.indptr)-1:]
        if key.startswith('T.'):
            return self.twist(float(key[1:]))
        if key=='I3':
            p=3*c['p']
            windows=[p<=self.n,(self.n<p)&(p<2*self.n),p>=2*self.n]
            a=sp.vstack([self.base.multiply(k) for k in windows],format='csr')
            perm=np.arange(a.shape[0]).reshape(3,-1).T.ravel()
            return nonempty(a[perm])
        if key.startswith('CNT') or key.startswith('TAU4'):
            h=self.plain(.2 if 'd' in key else 0)
            if key.startswith('CNT'):
                masks=[c['Om']==int(j) for j in key.split('d')[0][3:]]
            else:
                masks=[self.arithmetic()[0]%4==2]
            return nonempty(sp.vstack([h.multiply(k) for k in masks],format='csr'))
        if key=='RHO':
            return nonempty(sp.csr_matrix(np.array([v*(self.m%16==cl)
                for v in self.arithmetic()[1:] for cl in range(1,16,2)],float)))
        if key.startswith('II'):
            return self.bilinear(key)
        raise KeyError(key)

    def arithmetic(self):
        if hasattr(self,'arith'):
            return self.arith
        # Divisor count and two character sums, by prime powers.
        a=self.m.copy()
        r=np.ones((3,len(a)),float)
        while (a>1).any():
            idx=np.flatnonzero(a>1)
            p=self.s['mf'][a[idx]].astype(int)
            x=a[idx]//p
            k=np.ones(len(x),int)
            while (x%p==0).any():
                j=x%p==0
                x[j]//=p[j]
                k[j]+=1
            r[0,idx]*=k+1
            r[1,idx]*=np.where(p%4==1,k+1,1-k%2)
            r[2,idx]*=np.where(p%8<4,k+1,1-k%2)
            a[idx]=x
        self.arith=r
        return r

    def bilinear(self,key):
        lo,hi=(.1,.3) if key=='II16lo' else ((.2,.5) if key=='IIl' else (.3,.5))
        repeat=1 if key=='IIl' else int(key[2:].removesuffix('lo'))
        rng=np.random.default_rng(7)
        k=max(2,int(self.n**lo))
        rows=[]
        while k<self.n**hi:
            bands=[]
            for d in range(k+1,2*k+1):
                if d%2:
                    ids=self.hits(d)
                    bands.append((d,ids,self.m[ids]//d))
            for _ in range(repeat):
                if key=='IIl':
                    a=b=self.s['lam']
                else:
                    a=rng.choice([-1.,1.],2*k+1)
                    b=rng.choice([-1.,1.],self.n+1)
                f=np.zeros(len(self.m))
                for d,i,j in bands:
                    f[i]+=a[d]*b[j]
                if f.any():
                    rows.append(sp.csr_matrix(f))
            k*=2
        return sp.vstack(rows,format='csr')


def nonempty(a):
    a.eliminate_zeros()
    return a[np.diff(a.indptr)>0]


def data(grid,rows):
    return (rows[:,grid.comp].tocsr(),np.asarray(rows.sum(axis=1)).ravel(),
            np.sqrt(np.asarray(rows.multiply(rows).sum(axis=1)).ravel()))
