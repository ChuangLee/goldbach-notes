"""R3 job 51. Keep the exact family/combination order. Write rows on stdout."""
from itertools import combinations
import json
from multiprocessing import get_context
from pathlib import Path
import sys
import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'x/rev/pred'))
import lib

NAMES='I3 I.6 I.7 CNT2 CNT3 CNT4 T.0 T.2 T.3 RLd RC3 WZS OL'.split()
HARD={'RLd','RC3','WZS','OL'}


def setup(n):
    global rows,comp
    s=lib.sieve(n)
    c=lib.ctx(n,'real')
    m=c['m']
    comp=~c['isp']
    pos=np.full(n+1,-1,np.int32)
    pos[m]=np.arange(len(m))
    def divide(t):
        col=[]
        for d in range(1,int(n**t)+1,2):
            z=pos[d::2*d]
            col.append(z[z>=0])
        idx=np.concatenate(col)
        return sp.csr_matrix((np.ones(len(idx)),idx,np.r_[0,np.cumsum(list(map(len,col)))]),
                             shape=(len(col),len(m)))
    def size(t):
        return (int(n**t)+1)//2
    a=divide(.7)
    I=a[:size(.5)]
    p=c['p']
    cen=(3*p>n)&(3*p<2*n)
    s4=c['mf']**4>n
    s5=cen&(c['mf']**5>n)
    om=c['Om']
    lam=c['lam']
    rows={'I':I,'I3':sp.vstack([I.multiply(k) for k in (3*p<=n,cen,3*p>=2*n)]),
          'I.6':a[size(.5):size(.6)],'I.7':a[size(.5):],
          'RLd':(lam-.18)*s5,'RC3':((om==3)-.4)*s5,'WZS':((om==3)-.49927925)*s4,'OL':lam*s4}
    for j in (2,3,4):
        rows[f'CNT{j}']=sp.csr_matrix((om==j).astype(float))
    for t in (0,2,3):
        # Flipping both sides by lambda(d) keeps an absolute-value row.
        rows[f'T.{t}']=a[:size(t/10)].multiply(lam)


def solve(names):
    a=sp.vstack([rows[i] for i in ('I',*names) if i not in HARD],format='csr')
    center=np.asarray(a.sum(axis=1)).ravel()
    rad=np.sqrt(np.asarray(a.multiply(a).sum(axis=1)).ravel())
    left=[a[:,comp],-a[:,comp]]
    rhs=[center+rad,rad-center]
    for i in names:
        if i in HARD:
            left.append(sp.csr_matrix(rows[i][comp]))
            rhs.append(np.zeros(1))
    A=sp.vstack(left,format='csr')
    b=np.concatenate(rhs)
    if len(names)==3:
        # Only the existence of a nonnegative weight matters for triples.
        r=linprog(np.zeros(A.shape[1]),A_ub=A,b_ub=b,method='highs-ipm')
        if r.status==2:
            return None
        if r.success:
            return 0.
    mat=sp.hstack([A,-b[:,None]],format='csc')
    r=linprog(np.r_[np.zeros(A.shape[1]),-1.],A_ub=mat,b_ub=np.zeros(len(b)),
              bounds=(0,1),method='highs-ipm')
    if not r.success:
        raise RuntimeError((names,r.message))
    return 1/r.x[-1]-1 if r.x[-1]>0 else None


def run(n,jobs):
    def emit(**kw):
        print(json.dumps(dict(mode='combo',N=n,**kw)),flush=True)
    with get_context('spawn').Pool(jobs,initializer=setup,initargs=(n,)) as pool:
        b0,*vals=pool.map(solve,[()]+[(i,) for i in NAMES],chunksize=1)
        pi={i:1. if b is None else round(1-b0/b,4) for i,b in zip(NAMES,vals)}
        emit(pi=pi,B0=round(b0,4))
        cuts=[]
        for k in (2,3):
            sets=[x for x in combinations(NAMES,k) if not any(set(z)<=set(x) for z in cuts)
                  and not any(pi[i]==1 for i in x)
                  and all(sum(i.startswith(a) for i in x)<2 for a in ('T.','I.'))]
            print(n,k,len(sets),file=sys.stderr,flush=True)
            for x,b in zip(sets,pool.imap(solve,sets)):
                p=max(pi[i] for i in x)
                if b is None:
                    cuts.append(x)
                    emit(cut=x,bottleneck=p,sum=round(sum(pi[i] for i in x),4))
                elif k==2:
                    emit(pair=x,Bstar=round(b,4),pi_joint=round(1-b0/b,4),pi_max=p)


if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]))
