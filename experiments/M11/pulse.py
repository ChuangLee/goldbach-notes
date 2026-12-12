"""Feed the residuals of the current best response back into a five-port search."""
from itertools import product
from scipy import sparse as sp
import numpy as np
import json
from report import read,HERE
from grid import Grid,data
from interior import group,price
from family import direct

TRAIN=[65536,262144]
TEST=[524288,1048576,1048576+42,1048576+172]


def pool():
    x=np.array(list(product(range(-2,3),repeat=5)))
    return x[(np.gcd.reduce(x,axis=1)==1)&(x@5**np.arange(5)>0)]


def respond(g,u,t,keep=None):
    om=g.c['Om']
    row=np.zeros(len(om))
    m=(om>=2)&(om<=6)
    row[m]=u[om[m]-2]
    twist=g.twist(t) if t!='T1' else g.base[:1].multiply(g.c['lam'])
    rows=sp.vstack([g.base[:keep],twist,sp.csr_matrix(row)],format='csr')
    a,b,r=data(g,rows)
    a,c,i=group(a)
    if keep is not None:
        v=direct(a,b,r,None,c)
        return (round(float(v),4) if v is not None else None),None
    v,w,_=price(a,b,r,c,tol=2e-10)
    if v is None:
        return None,None
    mass=np.bincount(om[g.comp],weights=(w/c)[i]-1,minlength=7)[2:7]
    return round(float(v),4),mass


def learn():
    x=pool()
    grids=[Grid(n) for n in TRAIN]
    scale=np.sqrt(np.array([np.bincount(g.c['Om'],minlength=7)[2:7] for g in grids])@(x*x).T)
    quiet=[]
    live=[]
    for r in read('R2/lp_cap.jsonl'):
        if r['tau']==1 and r['N'] in TRAIN and r['th2'] in (0,.2):
            j=TRAIN.index(r['N'])
            y=np.array([r['mass_by_Omega'][str(k)] for k in range(2,7)])
            (live if r['th2'] else quiet).append((y@x.T)/scale[j])
    taken=[]
    archive=[]
    for step in range(12):
        floor=np.min(live,axis=0)
        force=np.maximum(floor,-np.max(live,axis=0))
        score=force-.25*np.max(np.abs(quiet),axis=0)
        score[taken]=-np.inf
        idx=int(np.argmax(score))
        taken.append(idx)
        u=x[idx]
        at=[]
        for j,g in enumerate(grids):
            base,_=respond(g,u,0)
            cap,y=respond(g,u,.2)
            at.append([base,cap])
            if y is not None:
                live.append((y@x.T)/scale[j])
        archive.append(dict(u=u.tolist(),score=round(float(score[idx]),3),train=at))
    return len(x),archive


TH=(0,'T1',.2)


def test(n,sel):
    g=Grid(n)
    return [[respond(g,np.array(u),t)[0] for t in TH] for u in sel]


def prefix(n,u):
    g=Grid(n)
    # First empty prefix of odd d in I, with a single twisted row d=1.
    a,b=0,g.base.shape[0]
    def probe(k):
        return respond(g,np.array(u),'T1',k)[0]
    if probe(b) is not None:
        return None
    while b-a>1:
        m=(a+b)//2
        if probe(m) is None:
            b=m
        else:
            a=m
    return [2*b-1,probe(a) if a else None]


if __name__=='__main__':
    count,history=learn()
    def key(rec):
        a=rec['train']
        return (sum(v is None for _,v in a),min(v or np.inf for _,v in a),-max(b or np.inf for b,_ in a))
    chosen=max(history,key=key)
    sel=[[0]*5,[0,1,0,0,0],chosen['u']]
    run={n:test(n,sel) for n in TEST}
    frontier={n:prefix(n,sel[-1]) for n in TRAIN+TEST}
    print(sel,run,frontier)
    (HERE/'pulse.json').write_text(json.dumps(dict(train=TRAIN,states=count,history=history,
        rows=sel,th2=TH,test=run,first_d=frontier),indent=2)+'\n')
