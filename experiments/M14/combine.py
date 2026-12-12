"""Validate the lift and reassemble job 58. Writes only to the run directory."""
from pathlib import Path
import json
import sys
import numpy as np
from band import Band


def sweep(b,k,tag,x):
    loop,u,v=b.graph(k)
    f,t=x[:-1],x[-1]
    assert f.min()>=-1.e-6 and f.max()<=t+1.e-6
    assert f[loop].max(initial=0)<=1.e-6 and np.max(f[u]+f[v])<=t+1.e-6
    sig=b.tol(tag[0],1)
    nominal=np.max(abs(b.M@f-b.cnt)/sig)
    assert nominal<=int(tag[1])+2e-6
    # On (0,1) each vertex changes side once. Update only incident rows.
    low=2*b.P<=b.N
    z=np.where(low,f/t,1-f/t).clip(0.,1.).round(8)
    M=b.M.tocsc()
    counts=np.asarray(M@low.astype(float))
    ids=np.argsort(z)
    ends=np.flatnonzero(np.diff(np.r_[z[ids],1.])>1e-7)
    start=0
    best=np.inf
    if z[ids[0]]>1e-7:
        best=float(np.max(abs(t*counts-b.cnt)/sig))
    for end in ends:
        for i in ids[start:end+1]:
            rows=M.indices[M.indptr[i]:M.indptr[i+1]]
            counts[rows]+=-1 if low[i] else 1
        best=min(best,float(np.max(abs(t*counts-b.cnt)/sig)))
        start=end+1
    return round(best,7)


def combine(root):
    data=[]
    for file in 'test4 test16 test65 small65 k8b extend65 sq65 local'.split():
        data+=list(map(json.loads,(root/f'{file}.jsonl').read_text().splitlines()))
    grid={(2**e,2**i,tag) for e in (12,14,16) for i in range(8+(e==16)) for tag in ('A1','A2','G1')}
    out=[]
    for N in (4096,16384,65536):
        b=Band(N)
        for r in sorted((r for r in data if r['N0']==N),key=lambda d:(d['k'],d['D'],d['tau'])):
            k=r['k']
            tag=r['D']+str(r['tau'])
            grid.remove((N,k,tag))
            if r['status']=='ok':
                sol=np.load(root/'sol'/f'{N}-{k}-{tag}.npy')
                assert abs(sol[-1]-r['t_sdp'])<1e-7
                r['axis_min_tau']=sweep(b,k,tag,sol)
            else:
                loop=b.graph(k)[0]
                bad=np.flatnonzero((b.M@(~loop).astype(float)==0)&(b.cnt>b.tol(r['D'],r['tau'])))
                assert len(bad)
                r['empty_row']=b.tags[bad[0]].tolist()
            out.append(r)
    assert not grid
    with (root/'two_sdp.jsonl').open('w') as f:
        for r in out:
            print(json.dumps(r,allow_nan=False),file=f)
    for group in ('A1','A2','G1'):
        a=[r for r in out if r['D']+str(r['tau'])==group]
        print(group,len(a),sum(r.get('axis_min_tau',100)<=r['tau']+1e-6 for r in a))
        print([r['t_sdp'] for r in a])


if __name__=='__main__':
    combine(Path(sys.argv[1]))
