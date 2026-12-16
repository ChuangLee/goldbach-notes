"""平衡三片的有标记双线性核，先查任意两端低标记都保持时是否可行。"""
from pathlib import Path
import sys,time,itertools
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
def data(N,C):
 B=2*N
 start=2*C
 m=N-3*C
 rows=[]
 for i in range(start,N-C):
    for j in range(i,N-C):
      for u in (1,2):
         k=B-u-i-j
         if k<j or k>=N-C: continue
         mult=1 if i==k else 3 if i==j or j==k else 6
         if u==1:
            xyz=[i+1,j,k] if i<j else ([i+.5,j+.5,k] if i<k else [i+1/3]*3)
         else:
            xyz=[i+1,j+1,k] if j<k else ([i+1,j+.5,k+.5] if i<k else [i+2/3]*3)
         rows.append((u,i,j,k,mult,B**3/np.prod(xyz)))
 a=np.array(rows)
 J=len(a)
 idx=a[:,1:4].astype(int)-start
 col=(idx+(a[:,0,None].astype(int)-1)*m).ravel()
 A=sp.coo_matrix((np.repeat(a[:,4],3)/6/B,(col,np.arange(3*J)//3)),shape=(2*m,J)).tocsr()
 t0=np.arange(start,N-C)/B
 tt=t0+.5/B
 base=1/tt+1/(1-tt)
 delta=(1/tt**2-1/(1-tt)**2)*.5/B
 tan=np.r_[base+delta,base-delta]
 return A,a[:,5],tan,a[:,4]/(6*B**2)
def solve(N=33,C=1,alpha=0,mode='strong',save=False):
 start=time.time()
 A,p,t,u=data(N,C)
 b=len(t)
 j=len(p)
 print("N",N,C,"t",b,"triples",j,"capacity",p@u,flush=True)
 if p@u<1:return None
 # n on triples (LP minimax + constant mixture)
 x=p/(p@u)
 r=linprog(np.r_[np.zeros(j),1.],A_ub=sp.hstack((A,-t[:,None])),b_ub=np.zeros(b),A_eq=np.r_[u,0.][None,:],b_eq=[1],bounds=list(zip(np.zeros(j),p))+[(0,None)],method='highs')
 if not r.success:return None
 g=alpha*r.x[:j]+(1-alpha)*x
 q=A@g
 print("a",round(max(q/t),4),"optimal",round(r.fun,4),"time",round(time.time()-start,3),flush=True)
 # row actions r[t,:] with signed integral 0 and individual upper p_i*t+q_i*g
 # Or allow b(t), giving high corrections.
 weak=mode=='weak'
 J=j+int(weak)
 M=sp.kron(sp.eye(b,format='csr'),sp.hstack((A,-t[:,None])) if weak else A,format='csr')
 select=np.arange(b*b).reshape((b,b)).T.ravel()
 l=np.triu_indices(b)
 paired=(M+M[select,:])[l[0]*b+l[1],:]
 U=sp.kron(sp.eye(b),sp.csr_matrix((np.r_[u,-1.] if weak else u)[None,:]),format='csr')
 rhsE=(t[:,None]*t-q[:,None]*q)[l]
 # maximal admissible uniform slack
 costE=(t[:,None]*t)[l]
 new=sp.hstack((-paired,costE[:,None]),format='csr')
 ub0=t[:,None]*p+q[:,None]*g
 if weak:
    W=sp.kron(sp.eye(b),sp.hstack((sp.eye(j),-p[:,None])),format='csr')
    new=sp.vstack([new,sp.hstack((W,sp.csr_matrix((b*j,1))))],format='csr')
    rhsE=np.r_[rhsE,ub0.ravel()]
    bounds=[(None,None)]*(b*J+1)
    for i,v in enumerate(t):bounds[(i+1)*J-1]=(-v,v)
 else:
    bounds=np.c_[np.repeat(-np.inf,b*j+1),np.r_[ub0.ravel(),np.inf]]
 r=linprog(np.r_[np.zeros(b*J),-1],A_ub=new,b_ub=rhsE,A_eq=sp.hstack((U,sp.csr_matrix((b,1)))),b_eq=np.zeros(b),bounds=bounds,method='highs')
 print("ok",r.success,"slack",r.x[-1] if r.success else r.message, "time",round(time.time()-start,3),flush=True)
 if save and r.success:
    np.savez("gate_search.npz",N=N,C=C,a=alpha,g=g,r=r.x[:-1].reshape(b,J),weak=weak)
 return r
if __name__=='__main__':
 if sys.argv[1:]:
  solve(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4],True)
 else:
  for n,c in [(32,1),(33,1),(30,1),(24,1)]:
   for z in [0,.5,1]:solve(n,c,z)
