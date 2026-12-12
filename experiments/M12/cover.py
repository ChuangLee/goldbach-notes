"""Search small integer null combinations, then price surviving column covers."""
import json
import sys
from itertools import product

import numpy as np
from engine import HERE,World
from port import ports


def tape(w):
    g=w.g
    model=json.loads((HERE/'model.json').read_text())['chosen']
    u=np.array(model['code'])
    response=np.asarray(u@ports(w,model['gate'])).ravel()
    return np.array([np.ones(len(g.m)),g.m%3==0,g.c['lam'],response])


def detect(w):
    R=tape(w)
    words,count=np.unique(R[:,w.g.comp].T,axis=0,return_counts=True)
    can=np.array(list(product(range(-2,3),repeat=len(R))))
    can=can[(can[:,-1]!=0)&(can[:,2]!=0)&(np.gcd.reduce(can,axis=1)==1)]
    can=can[(can@R[:,~w.g.comp].sum(axis=1))>0]
    weights=(can@words.T!=0)@count
    return can[np.argmin(weights)].tolist()


def compress(w,code):
    g=w.g
    R=tape(w)
    v=np.asarray(code)@R
    gain=float(v.sum())
    penalty=float(np.abs(code)@[w.G,w.G,np.sqrt(w.size),np.linalg.norm(R[3])])
    pos=np.flatnonzero((v>0)&g.comp)
    costs=g.base.sum(axis=1).A1+w.G
    A=g.base[:,pos]
    chosen=[]
    live=np.ones(len(pos),bool)
    need=v[pos].copy()
    while live.any():
        score=(A@need)/costs
        j=int(np.argmax(score))
        if score[j]<=0:
            break
        hit=A[j].indices
        amount=float(need[hit].max())
        chosen.append([2*j+1,int((need[hit]>0).sum()),amount])
        live[hit]=False
        need[hit]=0.
    expense=sum(costs[d//2]*x for d,k,x in chosen)
    return dict(N=w.n,positive=len(pos),negative=int(((v<0)&g.comp).sum()),cover=chosen,
                surplus=round(float(gain-penalty-expense),3),gain=gain,penalty=round(penalty,3),
                cost=round(float(expense),3))


if __name__=='__main__':
    code=detect(World(262144))
    for n in map(int,sys.argv[1:]):
        print(json.dumps(dict(code=code,**compress(World(n),code))),flush=True)
