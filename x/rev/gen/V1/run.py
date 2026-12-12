#!/usr/bin/env python3
"""tools/run-limited.sh -m 2 python3 -B x/rev/gen/V1/run.py
Memory at X=262144: sieve/tau/world buffers <30 MiB, divisor panels <4 MiB
per world, small sparse HiGHS LPs. Exhaustive signed witnesses use a
262144-point modular NTT (<24 MiB scratch) and <101 MiB of int32 divisor
columns. Budget <400 MiB RSS. One solver or dense sweep at a time.
"""
import sys
sys.dont_write_bytecode=True
from pred import Data, HERE, HI, LO, TH, TW, US, TS, lib
from model import Program
import json
import numpy as np


def configurations():
    seen=set()
    def add(c,a,b,u,t=()):
        cfg=(tuple(c.split()),a,b,u,tuple(t))
        if cfg not in seen:
            seen.add(cfg); return [cfg]
        return []
    for u in US:
        for a in TH:
            for t in TS:
                yield from add('I D',a,None,u,[t])
            yield from add('I D',a,None,u,TS)
            for layers in ('C2','C3','C4','C2 C3','C2 C4','C3 C4','C2 C3 C4'):
                if any(int(v[-1])>=u for v in layers.split()): continue
                yield from add('I '+layers,a,None,u)
            for t in ('1/4','1/2','1'):
                yield from add('I D C3',a,None,u,[t]) if u>3 else ()
            yield from add('I D C2 C3 C4',a,None,u,TS)
            yield from add('I tau',a,None,u)
            for b in TW:
                yield from add('I T',a,b,u)
                yield from add('I T D',a,b,u,['1/2'])
                yield from add('I T D',a,b,u,['1'])
                yield from add('I T D C2 C3 C4 tau',a,b,u,TS)
                yield from add('I T D rawD C2 C3 C4 tau',a,b,u,TS)
        for t in TS:
            yield from add('D',0,None,u,[t])
        yield from add('D',0,None,u,TS)
    yield from add('tau',0,None,0)
    for t in TS: yield from add('rawD',0,None,0,[t])
    yield from add('rawD',0,None,0,TS)
    yield from add('I rawD tau',5,None,5,TS)


def pack(at,x):
    return [[list(k),str(c)] for k,c in zip(at,x) if c]


def fit():
    data=Data(LO,HI,'real')
    front=[]; records={}
    for i,cfg in enumerate(configurations(),1):
        classes,a,b,u,ts=cfg
        p=Program(cfg,data); nominal,robust,margin,rad,high=p.fit()
        gains,cost,rr=p.scores(robust); worst=int(np.argmin(rr))
        name=f'v{i:04}'
        rec=dict(nominal=pack(p.at,nominal),robust=pack(p.at,robust),radius_upper=high,
                 witness_N=data.ns[worst],robust_margin=float(min(gains)),witness_gain=float(gains[worst]),witness_cost=float(cost[worst]))
        records[name]=rec
        front.append([list(classes),a/10,b/10 if b is not None else None,u or None,list(ts) or None,margin,rad,{'policy':'shared-sieve','id':name}])
        if i%80==0: print('LP',i,flush=True)
    with (HERE/'frontier.json').open('w') as f:
        f.write('[\n'+',\n'.join(json.dumps(row,separators=(',',':'),allow_nan=False) for row in front)+'\n]\n')
    with (HERE/'certificates.json').open('w') as f:
        json.dump({'window':[LO,HI],'Ns':data.ns,'records':records},f,separators=(',',':'),allow_nan=False)
    return front,records,data


if __name__=='__main__':
    from finish import complete, verify, verify_probes
    if sys.argv[1:]==['--probes']:
        verify_probes()
        sys.exit(0)
    if sys.argv[1:]==['--check']:
        verify()
        sys.exit(0)
    if sys.argv[1:]==['--replay']:
        front=json.loads((HERE/'frontier.json').read_text())
        rec=json.loads((HERE/'certificates.json').read_text())['records']
        data=Data(LO,HI,'real')
    elif not sys.argv[1:]:
        front,rec,data=fit()
    else:
        raise SystemExit('usage: run.py [--replay|--check|--probes]')
    complete(front,rec,data)
