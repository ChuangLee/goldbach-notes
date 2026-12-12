"""Train a signed ternary response from the dual of a compressed tolerance LP."""
import json
import sys
import time
import numpy as np
from port import ports,quiet,train,readout,World,HERE
from scipy import sparse as sp
from bv import budgets

TRAIN=(65536,262144)
GATES=(2,3,5,7,11)
HOLD=(524288,1048576,1048578,1048580,1048590,1048618,1048748,2097152,4194304,8388608,16777216)


def learn():
    worlds=[World(n) for n in TRAIN]
    seed=json.loads((HERE.parent/'M11/pulse.json').read_text())['rows'][-1]
    candidates={}
    pressures=[]
    for w in worlds:
        for gate in GATES:
            P=ports(w,gate)
            tau,u=train(w,P,[quiet(w,P)])
            pressures.append([w.n,gate,round(float(tau),5),u.round(6).tolist()])
            if tau>0.01:
                # Saturate to ternary and transfer the same code across both scales.
                candidates[gate,tuple(np.rint(u).astype(int).tolist())]=None
    candidates[2,tuple(seed+seed)]=None
    pool=[]
    for gate,code in candidates:
        scores=[]
        for w in worlds:
            P=ports(w,gate)
            v=np.array(code)
            base=readout(w,P,None,False)
            alone=readout(w,P,v,False)
            tau,_=train(w,sp.csr_matrix(v[None,:])@P)
            scores.append([base,alone,round(float(tau),5)])
        pool.append(dict(gate=gate,code=code,eval=scores))
    ok=[rec for rec in pool if all(a==b for a,b,t in rec['eval'])]
    best=max(ok,key=lambda rec:min(s[-1] for s in rec['eval']))
    return dict(train=TRAIN,seed=seed,pressure=pressures,pool=pool,chosen=best)


def test(n,model):
    w=World(n)
    gate=model['chosen']['gate']
    v=np.array(model['chosen']['code'])
    seed=np.array(model['seed']*2)
    P=ports(w,gate)
    S=ports(w,gate,True)
    def probe(Q,code,T,eps=None):
        start=time.monotonic()
        val=readout(w,Q,code,T,eps)
        print(n,val,round(time.monotonic()-start,2),file=sys.stderr,flush=True)
        return val
    vals=[probe(P,None,False),probe(P,None,True),probe(P,v,False),probe(P,v,True),
          probe(S,v,True),probe(P,seed,True)]
    bv=[]
    if n in (262144,1048576):
        for eps in [budgets(n)[3],budgets(n)[0]]:
            bv.append([eps,probe(P,None,False,eps),probe(P,None,True,eps),probe(P,v,False,eps),
                       probe(P,v,True,eps),probe(P,seed,True,eps)])
    return dict(N=n,G1=vals,BV=bv)


if __name__=='__main__':
    if sys.argv[1:]==['train']:
        model=learn()
        print(json.dumps(model,indent=2,allow_nan=False))
    else:
        model=json.loads((HERE/'model.json').read_text())
        for n in list(map(int,sys.argv[1:])) or [TRAIN[1],*HOLD]:
            print(json.dumps(test(n,model),allow_nan=False),flush=True)
