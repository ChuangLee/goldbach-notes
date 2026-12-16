from four_dual import *
from scipy.optimize import linprog
from itertools import combinations
from functools import lru_cache
def solve_cross(B,extra=True,theta=None,absp=False,show=False,save=False):
 assert B%2==1
 rows=[(B,)]+list(partitions(B,2))+list(partitions(B,3))+[t for t in partitions(B,4) if max(t)*2<B]
 C=[t for t in rows if len(t)==3 and max(t)*2<B]
 Q=[t for t in rows if len(t)==4]
 Cidx={t:i for i,t in enumerate(C)}; Qidx={t:i for i,t in enumerate(Q)}
 n=len(C);m=len(Q)
 idx={t:i for i,t in enumerate(rows)}
 massvec=np.array([mass(t,B) for t in rows]);M3=np.array([mass(t,B) for t in C])
 M4=np.array([mass(t,B) for t in Q])
 V=np.zeros((len(rows),m+n),np.int32)
 V[0,:n]=2
 for i,t in enumerate(C):
    V[idx[t],i]=1
    for a in t: V[idx[(a,B-a)],i]-=1
 for j,q in enumerate(Q):
    V[idx[q],n+j]=1
    for a in q:V[idx[(a,B-a)],n+j]-=1
    for a,b in combinations(q,2):
        if 2*(a+b)<B:
            V[idx[(a,b,B-a-b)],n+j]-=1
            V[idx[(a,B-a)],n+j]+=1
            V[idx[(b,B-b)],n+j]+=1
 assert np.max(np.abs(V.sum(0)))==0
 @lru_cache(None)
 def probe(t):
    p=np.zeros(len(rows))
    if t:
        for i,z in enumerate(rows):
            p[i]=sum(a==t for a in combinations(z,len(t)))
    else:p+=1
    return p@V
 marks=sorted({q for t in rows for j in range(1,len(t)) for q in combinations(t,j) if 2*sum(q)>B})
 marks=[q for q in marks if np.any(probe(q))]
 @lru_cache(None)
 def available(q,y):
    x=sum(q)
    h=x+y-B
    if theta is not None:return max(x,y)<=theta*B
    if 14*(x+y)+5*max(x,y)<17*B:return True
    if extra and max(x,y)*13<7*B:return True
    for j in range(1,len(q)):
     for v in combinations(q,j):
        d=sum(v)
        if (d>h and d<4*B-5*x-2*y and 2*x+3*y<3*B):return True
        for k in range(2,6):
            if 2*k*h<y and d>2*h and (k-1)*d>(k-1)*2*h+2*y-B and d<x-(2*k-1)*h:return True
    return False
 E=[(i,j) for i,t in enumerate(marks) for j,s in enumerate(marks[:i+1]) if available(t,sum(s)) or available(s,sum(t))]
 print('input',B,'C,Q,marks,cal',n,m,len(marks),len(E),flush=True)
 def vecs(A,ij):
    idxi,idxj=np.array(ij).T
    p=sp.csr_matrix(A)[idxi];q=sp.csr_matrix(A)[idxj]
    def kron_cols(a,b):
        v=sp.hstack([b.multiply(a[:,i]) for i in range(a.shape[1])],format='csr')
        return v
    symidx=np.arange(n*n).reshape(n,n).T.ravel()
    z=kron_cols(p[:,:n],q[:,:n]);z=(z+z[:,symidx])*.5
    it=np.flatnonzero(np.triu(np.ones((n,n))).ravel())
    z=z[:,it].multiply(np.where(it//n==it%n,1,2))
    off=kron_cols(p[:,n:],q[:,:n])+kron_cols(q[:,n:],p[:,:n])
    return sp.hstack([z,off],format='csr')
 use=[(i,j) for i,t in enumerate(rows) for j,s in enumerate(rows[:i+1]) if len(t)+len(s)<8 and (i,j)!=(0,0)]
 L=vecs(V,use)
 rhs=np.array([massvec[i]*massvec[j] for i,j in use])
 O=vecs(V,[(0,0)]).toarray().ravel()
 if E:
    constraints=vecs(np.array([probe(q) for q in marks]),E)
 else:constraints=sp.csr_matrix((0,len(O)))
 if absp:
    L=sp.vstack((L,-L),format='csr');rhs=np.r_[rhs,rhs]
 print('LP',L.shape,L.nnz,constraints.shape,constraints.nnz,flush=True)
 lp=linprog(O,A_ub=-L,b_ub=rhs,A_eq=constraints,b_eq=np.zeros(len(E)),bounds=(None,None),method='highs-ipm')
 print('out',B,theta,extra,absp,M3.sum(),M4.sum(),1+lp.fun if lp.success else lp.message,flush=True)
 if show and lp.success:
    y=-lp.ineqlin.marginals
    for k in range(2,8):
        keys=[i for i,(a,b) in enumerate(use) if len(rows[a])+len(rows[b])==k and y[i]>1e-7]
        print(k,len(keys),sum(y[j]*rhs[j] for j in keys),flush=True)
 if save and lp.success:
    np.savez('cross_%d.npz'%B,sol=lp.x,y=lp.ineqlin.marginals,eq=lp.eqlin.marginals,C=C,Q=Q)
 return lp
if __name__=='__main__':
 for x in sys.argv[1:]:
    solve_cross(int(x),show=True)
