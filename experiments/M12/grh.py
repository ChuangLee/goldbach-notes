"""R4 job 60. G1, with a sparse active set for the extra I rows."""
import sys
import math
import json
import time
import numpy as np
from engine import World,rnd,cap,group,price


def gcap(w,kappa=1.,level=.5,**kw):
    a,b,r,c,E,H,inv=w.setup(kappa=kappa,level=level,**kw)
    if level==.5:
        return cap(a,b,r,c,E,H,None)
    # Reconstruct a feasible assignment over all columns, then add violated rows.
    use=np.ones(len(b),bool)
    use[w.g.base.shape[0]:w.g.plain(level).shape[0]]=False
    while True:
        x,_,j=group(a[use])
        count=np.bincount(j,weights=c)
        v,mass,_=price(x,b[use],r[use],count,tol=2e-10)
        if v is None:
            return None
        delta=np.abs(a@((mass/count)[j]*c)-b)-r
        add=(delta>1e-6)&~use
        if not np.any(add):
            return v
        use|=add


def run(w,part):
    n=w.n
    def emit(**kw):
        print(json.dumps(dict(mode='grh',N=n,G1=round(w.G,2),sqrt_pi=round(math.sqrt(w.size),2),**kw)),flush=True)
    cache={}
    def solve(t=0.,extra=(),**kw):
        key=(t,extra,tuple(sorted(kw.items())))
        if key not in cache:
            start=time.monotonic()
            cache[key]=gcap(w,t=t,extra=extra,**kw)
            print(key,rnd(cache[key]),round(time.monotonic()-start,2),file=sys.stderr,flush=True)
        return cache[key]
    G=w.g
    ts=(0.,.2,.3,.4)
    if part!='hard':
        m=G.base.shape[0]
        nv=int((G.base.sum(axis=1).A1<w.G).sum())
        emit(info=dict(rows_I=m,rows_with_A_d_below_G1=nv,d_eff=2*(m-nv),
                       th1_eff=rnd(math.log(max(2*(m-nv),2))/math.log(n)),G2_over_pi=rnd(math.sqrt(n)*math.log(n)**2/w.size)))
        base={t:solve(t) for t in (0.,.1,.2,.3,.4,.45,.5)}
        emit(fam='base',Bstar={t:rnd(v) for t,v in base.items()})
        for k in (.5,2.):
            emit(fam='base',kappa=k,Bstar={t:rnd(solve(t,kappa=k)) for t in (0.,.3,.4,.45,.5)})
        C=('CNT2','CNT3')
        D=C+('CNT4',)
        fam={'I.7g':(int(np.count_nonzero(np.diff(G.full.indptr)))-m,dict(level=.7)),
             'I3g':(w.mats['I3'].shape[0],dict(tri=True)),
             'CNT2':(1,dict(extra=C[:1])),'CNT3':(1,dict(extra=C[1:])),
             'CNT23':(2,dict(extra=C)),'CNT234':(3,dict(extra=D)),
             'TAU4':(1,dict(extra=('TAU4',))),'T.0':(1,{})}
        for name,(length,kw) in fam.items():
            B={t:solve(max(1e-9,t) if name=='T.0' else t,**kw) for t in ts}
            shift={t:None if v is None else rnd(math.log2(v/base[t])) if base[t] and v>0 else 'base<=0'
                   for t,v in B.items()}
            emit(fam=name,rows=length,Bstar={t:rnd(v) for t,v in B.items()},shift_log2=shift,
                 pi=1. if B[0.] is None else rnd(1-base[0.]/B[0.]) if B[0.] else 0.)
        cuts={'I3,CNT3,T.0':dict(t=1e-9,extra=C[1:],tri=True),
              'I.7,CNT2,CNT3':dict(level=.7,extra=C),'CNT3,T.3':dict(t=.3,extra=C[1:]),
              'I.7,T.4':dict(level=.7,t=.4),'I3,I.7,T.3':dict(tri=True,level=.7,t=.3),
              'I3,CNT3,T.2':dict(tri=True,extra=C[1:],t=.2),'CNT23,T.2':dict(extra=C,t=.2),
              'CNT23,T.3':dict(extra=C,t=.3),'CNT234,T.3':dict(extra=D,t=.3),'CNT23,T.4':dict(extra=C,t=.4),
              'CNT3,T.4':dict(extra=C[1:],t=.4),'T.5':dict(t=.5),
              'CNT3,T.45':dict(extra=C[1:],t=.45),'CNT23,T.45':dict(extra=C,t=.45)}
        for name,kw in cuts.items():
            v=solve(**kw)
            emit(cut=name,Bstar=rnd(v),dead=v is None)
    if part!='plain':
        b0=solve()
        for pair in [('OL',),('RLd',),('RC3',),('WZS',),('LAY',),('RC3','RLd'),('OL','WZS'),('OL','RLd'),('OL','RC3')]:
            for name,kw in [('',{}),('+I3g',dict(tri=True)),('+T.3',dict(t=.3))]:
                v=solve(hard=pair,**kw)
                emit(hard='&'.join(pair)+name,Bstar=rnd(v),dead=v is None,pi=1. if v is None else rnd(1-b0/v) if v else 0.)


if __name__=='__main__':
    run(World(int(sys.argv[1])),sys.argv[2] if len(sys.argv)>2 else 'all')
