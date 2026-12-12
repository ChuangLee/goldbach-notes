"""Grow a small set of G rows from interval and low-modulus failures."""
import copy
import sys
import json
from pathlib import Path
import numpy as np
from fold import Band,Fold,Tape


def run(root,b,cap,k):
    q=copy.copy(b)
    g=Fold(b,k)
    use=b.tags[:,0]<=12
    x=None
    best=np.inf
    weight=1.2
    for j in range(8):
        q.M=b.M[use]
        q.cnt=b.cnt[use]
        t=Tape(q,weight,'G')
        x,val,it=t.evolve(g,cap,1.,14+j,650,.85,init=x,quiet=True,
                          word=(30,[(.85,.98),(.6,.97),(.71,.999)]))
        err=np.abs(b.M@x-b.cnt)/b.G
        tau=float(err.max())
        if tau<best:
            best=tau
            hit=x
        if best<=1+1e-8:
            np.save(root/f'G-{b.N}-{k}-{cap}.npy',hit)
            break
        new=(err>.93)&~use
        if new.any():
            use|=new
        else:
            weight*=1.4
            x=None
    return dict(N0=b.N,k=k,cap=cap,tau=best,passes=j+1,rows=int(use.sum()))


if __name__=='__main__':
    b=Band(int(sys.argv[2]))
    for task in sys.argv[3:]:
        c,k=map(int,task.split(','))
        print(json.dumps(run(Path(sys.argv[1]),b,c,k)),flush=True)
