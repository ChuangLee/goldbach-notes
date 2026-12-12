"""Choose a chart from the compressed packet and walk repeated moves of dark labels."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr


def chart(n,packet):
    # Find a scalar chart for the abstract ports. Fix two unrelated IDs as a gauge.
    rows=[]
    for a in packet:
        rows.extend((i,j,a[0,0],a[0,1]) for i,j in a[1:])
    m=len(rows)
    ij=np.array(rows).ravel()
    R=coo_matrix((np.tile([1.,1.,-1.,-1.],m),(np.repeat(np.arange(m),4),ij)),shape=(m,n)).tocsr()
    x=np.r_[0.,1.,lsqr(R[:,2:],-R[:,1].toarray().ravel(),atol=1e-13,btol=1e-13)[0]]
    assert np.max(abs(R@x))<1e-6
    delta=np.diff(np.sort(x)).min()
    assert delta>1e-8
    return np.rint((x-x.min())/delta).astype(int)


def walk(s,packet,masks):
    x=chart(len(s),packet)
    ids,weight=np.unique(s,return_counts=True)
    addr=x[ids//len(x)]+x[ids%len(x)]
    assert len(np.unique(addr))==len(ids)
    ends=[]
    for m in masks:
        keep=~np.isin(ids,s[np.ix_(m,m)])
        mass=dict(zip(addr[keep].tolist(),weight[keep].tolist()))
        # Learn the move from collisions of displacements among dark symbols.
        dark=sorted(mass)
        best=(0,)
        for j,a in enumerate(dark):
            for b in dark[j+1:]:
                step=b-a
                if a-step in mass:
                    continue
                w=mass[a]+mass[b]
                end=b
                while end+step in mass:
                    end+=step
                    w+=mass[end]
                best=max(best,(w,a,end,step))
        w,a,b,step=best
        t=[int(ids[addr==v].item()) for v in (a,b)]
        ends.append(dict(move=step,span=(b-a)//step+1,weight=w,ends=t))
    common=set.intersection(*(set(row['ends']) for row in ends))
    pairs=[np.argwhere(np.triu(s==g)).tolist() for g in sorted(common)]
    return dict(routes=ends,outputs=pairs)


if __name__=='__main__':
    import json
    import sys
    from planes import run
    for path in sys.argv[1:]:
        with open(path) as f:
            obj=json.load(f)
        n=obj['n']
        packet=list(map(np.asarray,obj['ops']))
        masks=[np.isin(np.arange(n),ids) for ids in obj['masks']]
        s,_,_=run(n,packet)
        print(json.dumps(dict(ports=n,**walk(s,packet,masks)),separators=(',',':')),flush=True)
