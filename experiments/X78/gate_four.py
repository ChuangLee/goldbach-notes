"""尝试给四片替换扩展可见阈值。浮点搜索。"""
from gate_search import *
import os,math
def blocks(N,C,T):
 B=2*N; m=N-3*C; D=N-C; S=2*C
 A,p,t,u=data(N,C)
 A=sp.vstack((A[:m],(A[:m]+A[m:])/2,A[m:]),format='csr')
 t=np.r_[t[:m],(t[:m]+t[m:])/2,t[m:]]
 # q density in dt da db for t large (index i) and a,b,c small (indices j,k,l)
 quad=[]
 for i in range(T,D):
  for j in range(B-D-i,T):
   for k in range(j,T):
    for e in [1,2,3]:
     l=B-e-i-j-k
     if k<=l<T:quad.append((i,j,k,l,e))
 print('quad',len(quad),'n3',len(p),flush=True)
 ecode={1:(.5,0,0),2:(.5,1,.5),3:(0,0,.5)}
 pairs={};cap=[];g4=[];q2=[];q3=[]
 for idx,(i,j,k,l,e) in enumerate(quad):
  groups=set(itertools.permutations((j,k,l)));mul=len(groups)
  # t*a*b*c <= T4
  gaps=[j,k,l,i]
  pivot=gaps[e-1]
  bump=(e-sum(x<pivot for x in gaps))/gaps.count(pivot)
  t4=math.prod(x+(1 if x<pivot else bump if x==pivot else 0) for x in gaps)/B**4
  g4.append(1/(6*t4))
  for u0,s in enumerate(ecode[e]):
   if s:
    for v,c in zip([i,j,k,l],[-1,1,1,1]):
     q2.append((u0*m+v-S,idx,mul*s*c/B**2))
  # given two remaining ordered shorts b, c the length in a,t triangular kernel maxima on vertices e-1
  for a,b,c in groups:
   if b>c: continue
   pair=(b,c,e)
   if pair not in pairs:
    pairs[pair]=len(pairs)
    t3=min(1/27,(b+1)*(c+1)*(B-b-c-2)/B**3) if B-b-c-2>c+1 else 1/27
    cap.append(1/(6*t3))
   q3.append((pairs[pair],idx,1/B))
 def mat(y,n):
  ii,jj,vv=zip(*y)
  return sp.coo_matrix((vv,(ii,jj)),shape=(n,len(quad))).tocsr()
 M2=mat(q2,3*m);M3=mat(q3,len(cap))
 return A,p,t,u,M2,M3,np.array(g4),np.array(cap),np.array(quad)
def opt(N,C,T,W4=1,B2=10):
 A,p,t,u,M2,M3,w,z,quad=blocks(N,C,T)
 c=sp.hstack([A,M2])
 mat=sp.vstack((c,-c,sp.hstack((sp.csr_matrix((len(z),len(p))),M3)),sp.hstack((A,sp.csr_matrix(M2.shape)))))
 y=np.r_[t,t,z,B2*t]
 g=np.r_[u,np.zeros(len(w))]
 r=linprog(-g,A_ub=mat,b_ub=y,bounds=np.c_[np.zeros(len(g)),np.r_[p,W4*w]],method='highs-ipm')
 print("param",N,C,T,W4,B2,"success",r.success,-r.fun if r.success else r.message,flush=True)
 if r.success:np.savez("gate_four.npz",N=N,C=C,T=T,W4=W4,B2=B2,g=r.x[:len(p)],q=r.x[len(p):],quad=quad)
if __name__=='__main__':opt(*map(int,sys.argv[1:4]),*map(float,sys.argv[4:]))
