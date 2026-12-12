"""Encode with a private permutation, then restore the numeric key for scoring only."""
from pathlib import Path
import sys
import json
import numpy as np
from words import shrink,rank
from planes import run

HERE=Path(__file__).resolve().parent
M14=HERE.parent/'M14'


def read(name):
    return [r for r in map(json.loads,(M14/name).read_text().splitlines())]


def make():
    E=[set(r['extra']) for r in read('reverse.jsonl') if r['extra']]
    assert len(E)==2
    # The two exceptional worlds wrote 41 and 32 consecutive forbidden sums.
    band={d for r in read('reverse.jsonl') if r['extra'] for d in range(1,r['k'])}
    return list(sorted(band|(E[0]^E[1])))


def encode(n,offsets,seed=15):
    rng=np.random.default_rng(seed)
    a=np.ones(n,bool)
    a[:3]=False
    a[4::2]=False
    for p in range(3,int(np.sqrt(n))+1,2):
        if a[p]:
            a[p*p::p]=False
    tags=np.flatnonzero(a)
    perm=rng.permutation(len(tags))
    P=tags[perm]
    pos=np.full(n,-1)
    pos[P]=np.arange(len(P))
    labels=rng.permutation(offsets)
    letters=[]
    for d in labels:
        v=n-2*d-P
        x=np.flatnonzero((v>=0)&(v<n))
        y=pos[v[x]]
        g=x<=y
        letters.append(np.stack([x[g],y[g]],axis=1))
    w=[np.array(r['x'])[perm]>0 for r in read('worlds.jsonl') if r['N0']==n]
    return P,labels,letters,[w[1],w[2],w[0]]


def audit(P,s,d,heads):
    bins=[]
    for table,op in [(s,np.add),(d,np.subtract)]:
        key=op.outer(P,P)
        assert np.array_equal(key,key.ravel()[table])
        ids=np.unique(table)
        _,pieces=np.unique(key.ravel()[ids],return_counts=True)
        bins.append([len(ids),len(pieces),int((pieces==1).sum())])
    for cand in heads:
        if cand:
            edges=np.array(cand['pairs'])
            t=int(P[edges[0]].sum())
            cand.update(label=t,total=int(np.isin(t-P,P)[2*P<=t].sum()))
    return bins


def experiment(n):
    P,labels,L,W=encode(n,make())
    ids,s,d,h,trace=shrink(len(P),L)
    heads=rank(s,L,W)
    a=audit(P,s,d,heads)
    result=dict(N=n,ports=len(P),letters=len(L),selected=labels[ids].tolist(),history=h,trace=trace,
                planes=a,heads=heads)
    print(json.dumps(result,separators=(',',':')),flush=True)


if __name__=='__main__':
    for N in sys.argv[1:]:
        experiment(int(N))
