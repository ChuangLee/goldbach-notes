"""Bracket the extra A1 cell at sqrt(N) by freezing the exterior."""
from pathlib import Path
import json
import sys
from band import Band,np,sp,math
from scipy.optimize import linprog


def center(b,k,width,freeze):
    n=b.N
    loop,u,v=b.graph(k)
    take=np.abs(b.P-n//2)<width
    ix=np.flatnonzero(take)
    inv=np.full(b.n,-1)
    inv[take]=np.arange(len(ix))
    good=(take[u]|take[v]) if freeze else (take[u]&take[v])
    u,v=inv[u[good]],inv[v[good]]
    both=(u>=0)&(v>=0)
    cross=np.unique(np.maximum(u[~both],v[~both]))
    u,v=u[both],v[both]
    J=len(ix)
    p=J+len(u)+len(cross)
    col=np.r_[np.arange(J),u,cross,v,np.full(p,J)]
    row=np.r_[np.arange(p),J+np.arange(len(v)),np.arange(p)]
    E=sp.csr_matrix((np.r_[np.ones(p+len(v)),-np.ones(p)],(row,col)),shape=(p,J+1))
    hi=np.r_[np.zeros(J+len(u)),-np.ones(len(cross))]
    sub=b.M[:,take]
    c=sub.sum(axis=1).A1
    select=(c>0) if freeze else (c==b.cnt)
    used=(b.tags[:,0]<0)&select
    for _ in range(30):
        X=sp.hstack([sub[used],sp.csr_matrix((int(used.sum()),1))])
        d=c[used]
        s=np.sqrt(b.cnt[used])
        sol=linprog(np.r_[np.zeros(J),1],A_ub=sp.vstack([E,X,-X]),b_ub=np.r_[hi,d+s,s-d],
                    bounds=np.column_stack([np.zeros(J+1),np.r_[np.where(loop[ix],0.,np.inf),np.inf]]),
                    method='highs-ipm')
        if sol.status==2:
            return np.inf,None
        if not sol.success:
            raise RuntimeError(sol.message)
        bad=select&(abs(sub@sol.x[:-1]-c)>np.sqrt(b.cnt)+1e-7)
        if not bad.any():
            x=np.ones(b.n+1)
            x[ix]=sol.x[:-1]
            x[-1]=sol.fun
            return sol.fun,x
        used|=bad
    raise RuntimeError('active set')


if __name__=='__main__':
    b=Band(65536)
    k=256
    for width in (512,1024,2048,4096):
        low,_=center(b,k,width,False)
        high,x=center(b,k,width,True)
        print(width,low,high,file=sys.stderr,flush=True)
        if abs(high-low)<1.e-7:
            np.save(Path(sys.argv[1])/'65536-256-A1.npy',x)
            print(json.dumps(dict(N0=b.N,k=k,D='A',tau=1,t_sdp=round(high,9),status='ok',
                                  method='center',width=width,lower=low)))
            break
    else:
        raise RuntimeError('nonlocal')
