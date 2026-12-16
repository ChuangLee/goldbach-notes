import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
import sys,time
def optimize(n,neg=0,cut=1,save=False):
 t0=time.time();h=1/(2*n)
 coords=np.arange(n)*h
 val=0
 for b in (1,2):
  idx=np.array([(i,j,2*n-b-i-j) for i in range(cut,n-cut) for j in range(i,n-cut) if j<=2*n-b-i-j<n-cut])
  mult=np.where(idx[:,0]==idx[:,2],1,np.where((idx[:,0]==idx[:,1])|(idx[:,1]==idx[:,2]),3,6))
  m=len(idx)
  # g upper via product surrogates, assign leftover to smallest coordinates
  xyz=(idx*h)
  if b==1:
   xy=xyz.copy()
   eq=idx[:,0]==idx[:,1]; all3=idx[:,0]==idx[:,2]
   xy[:,0]+=h;xy[eq,:2]=xyz[eq,:2]+h/2;xy[all3,:]=xyz[all3,:]+h/3
  else:
   xy=xyz.copy()+h
   eq=idx[:,2]==idx[:,1];all3=idx[:,0]==idx[:,2]
   xy[:,2]-=h;xy[eq,1:]=xyz[eq,1:]+h/2;xy[all3,:]=xyz[all3,:]+2*h/3
  ub=1/np.prod(xy,axis=1)
  A=sp.coo_matrix((np.repeat(mult,3)/3*h/2,(idx.ravel(),np.arange(3*m)//3)),shape=(n,m)).tocsr()
  a=coords+(b-1)*h
  mid=coords+.5*h
  rhs=1/mid+1/(1-mid)+(a-mid)*(-1/mid**2+1/(1-mid)**2)
  r=linprog(-mult*h*h/6,A_ub=sp.vstack((A,-A)),b_ub=np.r_[rhs,rhs],bounds=np.c_[-neg*ub,ub],method='highs',options={'primal_feasibility_tolerance':1e-9})
  assert r.success
  print(n,b,m,'val',-r.fun,'nonzero',sum(r.x>1e-9),'time',round(time.time()-t0,2),flush=True)
  if save:
   import lzma
   with lzma.open(f'tri{n}-{cut}-{b}.bin.xz','wb') as out:
    out.write(np.floor(np.maximum(0,r.x)*(1-2e-7)*10**6).astype('<u8').tobytes())
  val-=r.fun
 print(n,neg,cut,'total',val,flush=True)
if __name__=='__main__':
 if not sys.argv[1:]:optimize(990,cut=2,save=True)
 for n in sys.argv[1:]:optimize(int(n))
