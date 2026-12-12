"""Collapse a spectral normal bundle to one linear readout. Score block and rank deletions."""
import json
import sys
import numpy as np
from spec import Model


def probe(n,c,dump=None):
    m=Model(n,.3)
    _,r=m.solve(c,iterations=1000,step=2 if c==1 else 5,weight=6.,log=1000)
    mats=m.normals
    spec=[np.linalg.svd(y,full_matrices=False) for y in mats]
    ranks=[int((v>1e-8).sum()) for _,v,_ in spec]
    if dump:
        np.savez_compressed(dump,**{f'Y{i}':y for i,y in enumerate(mats)},
                            addr=m.adj(mats),N=n,c=c)
    def score(ks,flip=False,power=1.,skip=0):
        machines=[]
        mass=0.
        rng=np.random.default_rng(13)
        for B,(u,v,h),k in zip(m.blocks,spec,ks):
            s=v[skip:k]**power
            y=(u[:,skip:k]*s)@h[skip:k]
            if flip:
                y*=rng.choice([-1.,1.],size=(len(y),1))
            machines.append(y)
            mass+=B.s*s.sum()
        addr=m.adj(machines)
        offset=sum(float(np.sum(y*B.R)) for B,y in zip(m.blocks,machines))
        return round(m.separate(addr,-offset)/mass,7) if mass>0 else None
    full=score(ranks)
    result=dict(N=n,c=c,status=r['status'],ranks=ranks,pressure=full,flip=score(ranks,True),
                tail=score(ranks,skip=3),
                powers={p:score(ranks,power=p) for p in (.5,.85,.95,1.05,1.15,1.5)},
                drop=[score([0 if k==j else z for j,z in enumerate(ranks)]) for k in range(3)],
                truncate={k:score([min(z,k) for z in ranks]) for k in (1,3,6,12,24)})
    return result


if __name__=='__main__':
    print(json.dumps(probe(int(sys.argv[1]),float(sys.argv[2]),*sys.argv[3:])))
