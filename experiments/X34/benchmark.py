"""Shared plan, three execution policies. Hash every branch and charge fresh plans."""
from statistics import median
from time import process_time_ns
import gc
import hashlib
import json
import numpy as np
from verify import read
from mine import atlas,language as terms
from check_ask import recover
import circuit
import inquire


def scalar(model,r):
    """Precompiled partitions. No NumPy and no sharing across answer columns."""
    w=r['weights']
    y=r['labels']
    code={}
    c=[1<<code.setdefault(inquire.key(a),len(code)) if b else 0 for a,b in zip(y,w)]
    v=len(model.sets)
    mass,labels,cost,depth,ask=([0]*v for i in range(5))
    for i,ops in enumerate(model.gates):
        if not ops:
            j=model.sets[i].bit_length()-1
            mass[i],labels[i]=w[j],c[j]
            continue
        _,a,b=ops[0]
        mass[i]=mass[a]+mass[b]
        tag=labels[i]=labels[a]|labels[b]
        if tag&(tag-1):
            loss,limit,gate=min((cost[a]+cost[b],max(depth[a],depth[b]),op) for op in ops
                                 for j,a,b in [op])
            ask[i]=gate
            cost[i],depth[i]=mass[i]+loss,limit+1
    def emit(i):
        if not ask[i]:
            j=next(h for h in inquire.members(model.sets[i]) if w[h])
            return dict(out=y[j])
        j,a,b=ask[i]
        return dict(ask=j,cost=1,arms=[[0,emit(a)],[1,emit(b)]])
    i=model.root
    return dict(collision=None,mass=mass[i],loss=cost[i],worst=depth[i],tree=emit(i))


def bench():
    by=recover(read('ask-plan'),read('ask'))
    requests=[s for s,x,t in by['real']+by['rotation']]
    rows=inquire.binary(5)
    expected=read('reuse')['sha256']
    values={}
    for trial in range(3):
        for name in (['scalar','batch','chunk'][trial:]+['scalar','batch','chunk'][:trial]):
            gc.collect()
            start=process_time_ns()
            model=circuit.Circuit(rows)
            prep=process_time_ns()
            if name=='scalar':
                out=[scalar(model,r) for r in requests]
            elif name=='chunk':
                out=[p for j in range(0,len(requests),128) for p in model.batch(requests[j:j+128])]
            else:
                out=model.batch(requests)
            end=process_time_ns()
            assert terms.digest([terms.digest(k) for k in out])==expected
            values.setdefault(name,[]).append([prep-start,end-prep])
            print(trial,name,values[name][-1],flush=True)
    out=dict(ns=values,sha256=expected,policies=len(requests),
             field=['plan','solve+emit'],median_ns={k:median([a+b for a,b in v]) for k,v in values.items()})
    path=atlas.HOME/'.cache/X34-benchmark.json'
    path.write_text(terms.code(out)+'\n')
    print(out['median_ns'])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    bench()
