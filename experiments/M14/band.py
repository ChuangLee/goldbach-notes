"""Two_sa graph and data, with no optimizer, I/O, or search at import time."""
import math
import numpy as np
import scipy.sparse as sp


class Band:
    def __init__(self,N):
        self.N=N
        Q=math.isqrt(N)
        sv=np.ones(N+1,bool)
        sv[:2]=False
        for i in range(2,Q+1):
            if sv[i]:
                sv[i*i::i]=False
        sv[2]=False
        self.P=P=np.flatnonzero(sv)
        self.n=n=len(P)
        self.idx=np.full(N+1,-1,dtype=np.int32)
        self.idx[P]=np.arange(n)
        rows=[]
        tags=[]
        def add(v,q):
            perm=np.argsort(v,kind='stable')
            cls,start=np.unique(v[perm],return_index=True)
            for a,ix in zip(cls,np.split(perm,start[1:])):
                if q<0 or math.gcd(int(a),q)==1:
                    rows.append(ix)
                    tags.append((q,a))
        for q in range(1,Q+1):
            add(P%q,q)
        h=N//2
        while h>=2*Q:
            add(P//h,-h)
            h//=2
        self.tags=np.asarray(tags)
        self.cnt=np.array(list(map(len,rows)),float)
        cols=np.concatenate(rows)
        self.M=sp.csr_matrix((np.ones(len(cols)),cols,np.r_[0,self.cnt.cumsum().astype(int)]),
                             shape=(len(rows),n))
        self.G=math.sqrt(N)*math.log(N)/(8*math.pi)

    def tol(self,D,tau):
        return tau*(np.sqrt(self.cnt) if D=='A' else np.full_like(self.cnt,self.G))

    def graph(self,k):
        # The overlap is exactly the loop set. Keep it in the original data targets.
        left=np.flatnonzero(2*self.P<self.N-2*k+2)
        loop=(2*self.P>=self.N-2*k+2)&(2*self.P<=self.N)
        u=[]
        v=[]
        for j in range(k):
            other=self.N-2*j-self.P[left]
            good=other>self.N//2
            right=self.idx[other[good]]
            ok=right>=0
            u.append(left[good][ok])
            v.append(right[ok])
        return loop,np.concatenate(u),np.concatenate(v)
