"""全非对称区域，有界二倍且单端任意。"""
from gate_four import *
def bounded(N,C,T,A,save=False):
 V,p,t,u,M2,M3,w,z,quad=blocks(N,C,T)
 alpha=1/A;beta=(1-1/A**2)/2
 print("input",N,C,T,A,flush=True)
 t1=sp.diags(1/t)@V;t2=sp.diags(1/t)@M2
 u0=sp.csr_matrix(t1.shape);u1=sp.csr_matrix(t2.shape)
 R=sp.hstack([-beta*t1,t1,t2])
 R3=sp.hstack([-beta*sp.eye(len(p)),sp.eye(len(p)),sp.csr_matrix((len(p),len(w)))])
 mat=sp.vstack((sp.hstack([t1,u0,u1]),R,-R,
       sp.hstack([u0,t1,t2]),R3,-R3,
       sp.hstack((sp.csr_matrix((len(z),2*len(p))),M3))),format='csr')
 y=np.repeat(np.array([A,alpha,0,1]),len(t));y=np.r_[y,alpha*p,0*p,alpha*z]
 obj=np.r_[np.zeros(len(p)),u,np.zeros(len(w))]
 fix=np.r_[u,np.zeros(len(p)+len(w))]
 bds=np.c_[np.zeros(len(obj)),np.r_[A*p,p,alpha*w]]
 r=linprog(-obj,A_ub=mat,b_ub=y,A_eq=(fix-obj)[None,:],b_eq=[0],bounds=bds,method='highs-ipm')
 print("result",-r.fun if r.success else r.message,flush=True)
 if save and r.success:
    np.savez("bounded_%d_%d_%d.npz"%(N,T,round(A*1000)),N=N,C=C,T=T,A=A,n=r.x[:len(p)],g=r.x[len(p):2*len(p)],q=r.x[2*len(p):],quad=quad)
if __name__=='__main__':bounded(*map(int,sys.argv[1:4]),*map(float,sys.argv[4:]),save=True)
