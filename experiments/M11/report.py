"""Read jobs 50 and 52 from the shared ledgers. Rebuild the two machine inputs."""
import json
import math
from pathlib import Path

import numpy as np
from grid import ROOT
from family import NAMES
from grow import THS
from phase import TH

HERE=Path(__file__).resolve().parent
NS=(262144,1048576)
ES=list(range(16,25))


def read(path):
    return map(json.loads,(ROOT/'x/rev/gen'/path).read_text().splitlines())


def growth():
    tab={(r['N'],r.get('fam','base'),r['th2']):r['Bstar']
         for r in read('R2/lp_cap.jsonl') if r['tau']==1}
    out=[]
    for name,ths in zip(('base','CNT3'),THS):
        for t in ths:
            vals=[tab[2**e,name,t] for e in ES]
            assert all(v is not None and v>0 for v in vals)
            y=np.log2(vals)
            slope=lambda lo: round(float(np.polyfit(ES[lo:],y[lo:],1)[0]),5)
            out.append(dict(fam=name,th2=t,Bstar=vals,g=slope(0),g20=slope(4),
                            step=np.diff(y).round(5).tolist()))
    return dict(log2N=ES,tau=1,series=out)


def families():
    f,p={},{}
    for r in read('R3/price.jsonl'):
        n=r['N']
        if n not in NS:
            continue
        if r['mode']=='fam':
            f[n,r['fam']]=r['Bstar']
        if r['mode']=='phase':
            p[n,r['th1'],r['th2']]=r['Bstar']
    rows={}
    for n in NS:
        base=f[n,'base']
        fam={}
        for name in NAMES:
            b=f[n,name]
            pi=1. if b['0.0'] is None else round(1-base['0.0']/b['0.0'],4)
            shift={t:round(math.log2(v/base[t]),3) if v is not None else None
                   for t,v in b.items()}
            fam[name]=dict(pi=pi,shift_log2=shift,Bstar=b)
        phase={}
        for t in (.5,.6,.7,.8):
            b=[p[n,t,u] for u in TH]
            i=b.index(None)
            assert all(v is None for v in b[i:])
            phase[t]=dict(first_null=TH[i],Bstar=b)
            if t<=.7:
                k='base' if t==.5 else 'I.'+str(round(10*t))
                assert all(p[n,t,u]==f[n,k][str(u)] for u in (.2,.3,.4))
        rows[n]=dict(fam=fam,phase=phase)
    return dict(phase_th2=TH,by_N=rows)


if __name__=='__main__':
    for name,compute in [('families',families),('growth',growth)]:
        (HERE/(name+'.json')).write_text(json.dumps(compute(),indent=2,allow_nan=False)+'\n')
