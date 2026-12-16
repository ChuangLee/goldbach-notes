#!/usr/bin/env python3
"""阶梯跳点、Gram 势能和真反射惯性的有限重放。"""
from collections import Counter
from fractions import Fraction
from math import log, prod
from pathlib import Path
from cross_test import tables
import json
import numpy as np

def controls(D):
    sp,mu,omega,pp=tables(D)
    div=[[] for _ in range(D+1)]
    for d in range(1,D+1):
        for n in range(d,D+1,d):
            div[n].append(d)
    atoms=[{} for _ in range(D+1)]
    address=set()
    for n in range(2,D+1):
        for d in div[n]:
            if mu[d]:
                q=Fraction(n,d*d)
                atoms[n][q]=mu[d]
                address.add(q)
    addr=sorted(address)
    grid=np.array(list(map(log,addr)))
    rank={q:i for i,q in enumerate(addr)}
    h0=log(1+1/D)
    assert np.min(np.diff(grid))>=h0-1e-13
    idx=[n for n in range(2,D+1) if mu[n]]
    J=np.zeros((D+1,len(grid)))
    for n in range(2,D+1):
        for q,j in atoms[n].items():
            J[n,rank[q]]=j
    I=-np.cumsum(J,axis=1)[:,:-1]
    G=(I*np.diff(grid))@I.T
    bad=0.
    for n in range(2,D+1):
        lam=log(pp[n]) if pp[n]==sp[n] else 0.
        bad=max(bad,abs(I[n]@np.diff(grid)-2*lam))
        mid=sum(mu[d]*abs(log(n/d**2)) for d in div[n])/4
        bad=max(bad,abs(sum(G[d,n//d] for d in div[n])/4-mid))
        for h in (h0,.3,1.1,log(n)):
            g0=sum(mu[d]*max(h-abs(log(n/d**2)),0) for d in div[n])
            g=sum(c*e*max(0,h-abs(log(u/v))) for d in div[n] for u,c in atoms[d].items() for v,e in atoms[n//d].items())
            bad=max(bad,abs(g+2*g0))
    assert bad<1e-9
    assert np.max(np.abs(J[idx]@J[idx].T-np.diag([2**omega[n] for n in idx])))==0
    thin=np.linalg.eigvalsh(G[np.ix_(idx,idx)])
    full=np.linalg.eigvalsh(G[2:,2:])
    assert thin[0]>=.5*h0-1e-11 and full[0]>0
    N=D+1
    rows=[x for x in idx if N-x in idx and x!=N-x and x>1 and N-x>1]
    block=G[np.ix_(rows,rows)]
    R=np.linalg.cholesky(block).T
    congruence=np.linalg.eigvalsh(R@np.fliplr(np.eye(len(rows)))@R.T)
    assert sum(congruence<0)==sum(congruence>0)==len(rows)//2
    witness=None
    for n in range(2,D+1):
        if mu[n] and omega[n]==3:
            witness=dict(n=n,trace=sum(G[d,n//d] for d in div[n]),rank=len(div[n])-2)
            break
    return dict(D=D,N=N,squarefree=len(idx),jump_grid=len(grid),h0=h0,max_identity_error=bad,min_sf=thin[0],min_all=full[0],
                paired_orbits=len(rows)//2,positive=int(sum(congruence>0)),negative=int(sum(congruence<0)),zero_trace_nonzero_rank=witness)

if __name__=="__main__":
    out=[controls(d) for d in (63,105,159,271,405)]
    print([(r["D"],r["max_identity_error"],r["min_sf"],r["negative"]) for r in out])
    Path("potential_test.json").write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n")
