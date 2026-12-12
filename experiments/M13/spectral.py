"""Emit R4-compatible spectral records. One sweep clips a bundle of SVD planes."""
import sys
import math
import json
from spec import Model


def run(n,th):
    m=Model(n,th)
    def emit(**row):
        print(json.dumps(dict(mode='spec',N=n,**row),allow_nan=False),flush=True)
    if not th:
        for b in m.blocks:
            emit(**b.ref)
    b0=float(m.B0)
    norms=[b.ratio(m.x0) for b in m.blocks]
    emit(th2=th,B0=round(b0,4),base_world_norm_over_real=[round(z,4) for z in norms])
    for c in (3.,2.,1.5,1.2,1.):
        if max(norms)<=1.002*c:
            rec=dict(status='ok',it=0,norms=norms,cuts=0,top3=0,t=b0,lower=b0,margin=None,err=0.)
        else:
            if th==0:
                step=15 if n==16384 else 50
            elif c<=1.2:
                step=5 if c==1.2 else 2
            elif c==1.5:
                step={16384:8,65536:35,262144:40}[n]
            else:
                step={16384:8,65536:20,262144:120}[n]
            _,rec=m.solve(c,iterations=30000,step=step,weight=6.,log=500)
        dead=rec['status']=='dead'
        t=max(b0,float(rec['t']))
        emit(th2=th,c=c,Bstar=None if dead else round(t,4),status=rec['status'],
             iters=rec['it'],cuts=rec['cuts'],pi=1. if dead else round(1-b0/t,4),
             shift_log2=None if dead else round(math.log2(t/b0),4),
             norms=None if dead else [round(z,6) for z in rec['norms']],
             method='spectral_bundle_DR',top3=rec['top3'],
             lower=None if dead else round(rec['lower'],6),
             excess=None if dead else round(rec['err'],8),
             separation=rec['margin'] if dead else None)


if __name__=='__main__':
    run(int(sys.argv[1]),float(sys.argv[2]))
