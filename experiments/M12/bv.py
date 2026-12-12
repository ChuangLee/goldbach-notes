"""R4 job 60, BV budgets including both powers of 1/log N."""
import json
import math
import sys

import numpy as np
from engine import World,rnd

C=('CNT2','CNT3')
CUTS={
    'CNT2,CNT3':dict(extra=C),
    'CNT3,T.0':dict(extra=C[1:],t=1e-9),
    'CNT3,T.2':dict(extra=C[1:],t=.2),
    'CNT3,T.3':dict(extra=C[1:],t=.3),
    'CNT2,CNT3,T.2':dict(extra=C,t=.2),
    'OL':dict(hard=('OL',)),
    'OL,WZS':dict(hard=('OL','WZS')),
    'RC3,RLd':dict(hard=('RC3','RLd')),
    'RC3,RLd,I3':dict(hard=('RC3','RLd'),tri=True),
    'EH.6:CNT2,CNT3':dict(level=.6,extra=C),
    'EH.7:CNT2,CNT3':dict(level=.7,extra=C),
    'EH.7:T.3':dict(level=.7,t=.3),
    'EH.7:T.4':dict(level=.7,t=.4),
    'EH.7:OL':dict(level=.7,hard=('OL',)),
    'EH.6:CNT3,T.2':dict(level=.6,extra=C[1:],t=.2),
    'CNT2,CNT3@10%':dict(extra=C,rel=.1),
    'EH.6:CNT2,CNT3@10%':dict(level=.6,extra=C,rel=.1),
    'EH.7:CNT2,CNT3@10%':dict(level=.7,extra=C,rel=.1),
}
TH=(0.,.2,.3,.4,.5)


def budgets(n):
    x=1/math.log(n)
    return (x*x,.01,.03,x,.1,.3)


def run(w,eps,part):
    def emit(**kw):
        print(json.dumps(dict(mode='bv',N=w.n,**kw)),flush=True)
    if part in ('all','base'):
        if eps==budgets(w.n)[0]:
            slack=np.sqrt(np.asarray(w.g.base.sum(axis=1)).ravel()).sum()/w.size
            emit(info=dict(G1=rnd(w.G),pi=w.size,R_total_slack_over_pi=rnd(slack),
                           inv_log=rnd(1/math.log(w.n)),inv_log2=rnd(eps)))
        values={}
        prev=1.
        for t in TH:
            if prev is not None:
                prev=w.solve(eps=eps,t=t)
            values[t]=rnd(prev)
        emit(fam='base',lvl=.5,eps=eps,Bstar=values)
    for key,kw in CUTS.items():
        if part!='all' and part!=str(kw.get('level',.5)) and part!=key:
            continue
        v=w.solve(eps=eps,**kw)
        emit(cut=key,eps=eps,Bstar=rnd(v),dead=v is None)


if __name__=='__main__':
    w=World(int(sys.argv[1]))
    for i in sys.argv[2].split(','):
        for part in sys.argv[3:] or ['all']:
            run(w,budgets(w.n)[int(i)],part)
