"""Optimize the SDP with a single shared threshold per connected component."""
import sys
import time
import json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.optimize._highspy._core import _Highs,HighsModelStatus,HighsStatus
from band import Band


def opt(b,k,D,tau):
    loop,u,v=b.graph(k)
    tol=b.tol(D,tau)
    n=b.n
    e=len(u)
    ids=np.arange(n)
    isolated=np.setdiff1d(ids[~loop],np.r_[u,v])
    m=e+len(isolated)
    row=np.r_[np.arange(e),np.arange(e),np.arange(e,m),np.arange(m)]
    col=np.r_[u,v,isolated,np.full(m,n)]
    edges=sp.csr_matrix((np.r_[np.ones(e+m),-np.ones(m)],(row,col)),shape=(m,n+1))
    h=_Highs()
    for name,val in [('output_flag',False),('threads',1),('solver','simplex'),
                     ('presolve','off'),('time_limit',350.)]:
        h.setOptionValue(name,val)
    cost=np.r_[np.zeros(n),1.]
    limit=np.r_[np.where(loop,0.,np.inf),np.inf]
    assert h.addCols(n+1,cost,np.zeros(n+1),limit,0,[],[],[])==HighsStatus.kOk
    def add(M,a,z):
        assert h.addRows(len(a),a,z,M.nnz,M.indptr,M.indices,M.data)==HighsStatus.kOk
    add(edges,np.full(m,-np.inf),np.zeros(m))
    used=np.zeros(len(tol),bool)
    pick=np.flatnonzero((b.tags[:,0]==1)|(b.tags[:,0]<0))
    tic=time.monotonic()
    batch=max(100,n//16)
    if n>6000 and k==8 and D=='A' and tau==1:
        # Reduce simultaneous changes of basis on the widest active family.
        batch=277
    for it in range(100):
        used[pick]=True
        add(b.M[pick],b.cnt[pick]-tol[pick],b.cnt[pick]+tol[pick])
        h.run()
        status=h.getModelStatus()
        if status==HighsModelStatus.kUnknown:
            h.clearSolver()
            h.setOptionValue('solver','ipm')
            h.setOptionValue('presolve','on')
            h.setOptionValue('primal_feasibility_tolerance',5e-7)
            h.setOptionValue('dual_feasibility_tolerance',5e-7)
            h.run()
            status=h.getModelStatus()
            h.setOptionValue('solver','simplex')
        if status==HighsModelStatus.kInfeasible:
            return dict(t_sdp=None,status='empty'),None
        if status!=HighsModelStatus.kOptimal:
            raise RuntimeError(str(status))
        sol=np.array(h.getSolution().col_value)
        f,t=sol[:-1],sol[-1]
        err=(np.abs(b.M@f-b.cnt)-tol)/tol
        pick=np.flatnonzero(err>1.e-7)
        print(b.N,k,D,tau,it,used.sum(),round(t,7),len(pick),round(err.max(),6),
              round(time.monotonic()-tic,2),file=sys.stderr,flush=True)
        if not len(pick):
            break
        pick=pick[np.argsort(-err[pick])[:batch]]
    else:
        raise RuntimeError('active set')
    assert max(np.max(f-t),np.max(-f),np.max(f[loop],initial=0),np.max(f[u]+f[v]-t,initial=0))<1e-6
    return dict(t_sdp=round(float(t),9),status='ok',loops=int(loop.sum()),edges=e,
                active=int(used.sum()),error=round(float(max(0,err.max())),11)),sol


if __name__=='__main__':
    b=Band(int(sys.argv[1]))
    for k in map(int,sys.argv[2].split(',')):
        for tag in sys.argv[3].split(','):
            D,tau=tag[0],int(tag[1])
            r,sol=opt(b,k,D,tau)
            if sol is not None:
                np.save(Path(sys.argv[4])/f'{b.N}-{k}-{tag}.npy',sol)
            print(json.dumps(dict(N0=b.N,k=k,D=D,tau=tau,**r)),flush=True)
