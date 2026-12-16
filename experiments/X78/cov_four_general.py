"""四原子上允许两枚合并后进入中心带，探索更长的低层证书。"""
from gate_search import *
import math
def blocks(N,C,S):
 B=2*N; D=N-C; m=N-S
 V,p,t,u=data(N,C)
 if S<2*C:
    m0=N-3*C
    V=sp.vstack([sp.csr_matrix((2*C-S,len(p))),V[:m0],sp.csr_matrix((C+2*C-S,len(p))),V[m0:],sp.csr_matrix((C,len(p)))],format='csr')
 elif S==2*C:
    m0=N-3*C
    V=sp.vstack([V[:m0],sp.csr_matrix((C,len(p))),V[m0:],sp.csr_matrix((C,len(p)))],format='csr')
 else:raise ValueError
 V=sp.vstack((V[:m],(V[:m]+V[m:])/2,V[m:]),format='csr')
 x=(np.arange(S,N)+.5)/B;b=1/x+1/(1-x);shift=(1/x**2-1/(1-x)**2)*.5/B
 t=np.r_[b+shift,b,b-shift]
 e2=[];e3=[];ids={};cap=[];vp=[];w=[];quad=[]
 for i in range(S,D):
  for j in range(i,D):
   for k in range(j,D):
    for e in (1,2,3):
     l=B-i-j-k-e
     if l<k or l>=D:continue
     nums=(i,j,k,l)
     pairs=[(a,b0,*(z for z in range(4) if z!=a and z!=b0)) for a in range(4) for b0 in range(a+1,4)]
     if any(nums[a]+nums[b0]==D-1 for a,b0,_,_ in pairs):continue
     short=[(c,d) for a,b0,c,d in pairs if nums[a]+nums[b0]<D]
     r=3-len(short)
     idx=len(quad)
     mul=len(set(itertools.permutations(nums)))
     pivot=nums[e-1]
     bump=(e-sum(v<pivot for v in nums))/nums.count(pivot)
     area=math.prod(v+(1 if v<pivot else bump if v==pivot else 0) for v in nums)/B**4
     quad.append((*nums,e))
     vp.append(2*r*mul*(1,4,1)[e-1]/(144*B**3))
     w.append(1/area)
     f=mul/(24*B**2)
     for a,v in enumerate(nums):
      sign=2-sum(a in q for q in short)
      if sign:
       for bnd,mul2 in enumerate(((.5,0,0),(.5,1,.5),(0,0,.5))[e-1]):
        if mul2:e2.append((bnd*m+v-S,idx,sign*f*mul2))
     for a,b0,c,d in pairs:
      h=nums[a]+nums[b0]
      if h<D or nums[c]+nums[d]<D:continue
      for pos in (0,1):
       if h+pos>=N:continue
       if e-pos not in (1,2):continue
       br=(1-pos)+int(e-pos==2)
       e2.append((br*m+h+pos-S,idx,f*(.5 if br==1 else 1)))
     for a,b0,c,d in set((nums[a],nums[b0],nums[c],nums[d]) for a,b0,c,d in pairs):
      if a+b0<D:continue
      key=(c,d,e)
      if key not in ids:
       ids[key]=len(cap)
       cap.append(B**3/((c+1)*(d+1)*(B-c-d-2)))
      e3.append((ids[key],idx,(1 if a==b0 else 2)/(2*B)))
 def matrix(lst,rows):
  i,j,v=zip(*lst)
  return sp.coo_matrix((v,(i,j)),shape=(rows,len(quad))).tocsr()
 print('triple',len(p),'quad',len(quad),flush=True)
 return V,p,t,u,matrix(e2,3*m),matrix(e3,len(cap)),np.array(w),np.array(cap),np.array(vp),np.array(quad)
def run(N,C,S,caps=(1.53,1.58),save=True,loose=False):
 V,p,t,u,M2,M3,w,z,vp,quad=blocks(N,C,S)
 t1=sp.diags(1/t)@V;t2=sp.diags(1/t)@M2
 u0=sp.csr_matrix(t1.shape);u1=sp.csr_matrix(t2.shape)
 for A in caps:
  alpha=1/A;beta=(1-alpha**2)/2
  R=sp.hstack([-beta*t1,t1,t2])
  R3=sp.hstack([-beta*sp.eye(len(p)),sp.eye(len(p)),sp.csr_matrix((len(p),len(w)))])
  mat=sp.vstack((sp.hstack([t1,u0,u1]),R,-R,
       sp.hstack([u0,t1,t2]),R3,-R3,
       sp.hstack((sp.csr_matrix((len(z),2*len(p))),M3))),format='csr')
  y=np.repeat(np.array([A,alpha,0,1+(0.5 if loose else 0)]),len(t));y=np.r_[y,alpha*p,0*p,alpha*z]
  obj=np.r_[np.zeros(len(p)),u,vp]
  fix=np.r_[u,np.zeros(len(p)+len(w))]
  bds=np.c_[np.zeros(len(obj)),np.r_[A*p,p,alpha*w]]
  r=linprog(-obj,A_ub=mat,b_ub=y,A_eq=(fix-obj)[None,:],b_eq=[0],bounds=bds,method='highs-ipm')
  print("trial",N,C,S,A,"result",-r.fun if r.success else r.message,flush=True)
  if save and r.success and -r.fun>1:
    np.savez("cov_general_%d_%d_%d.npz"%(N,S,round(A*1000)),N=N,C=C,S=S,A=A,n=r.x[:len(p)],g=r.x[len(p):2*len(p)],q=r.x[2*len(p):],quad=quad)
if __name__=='__main__':run(*map(int,sys.argv[1:4]),caps=tuple(map(float,sys.argv[4:])))
