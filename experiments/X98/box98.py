#!/usr/bin/env python3
"""Grid relaxation for a signed short-marker annihilator. The atom P is free."""
from math import factorial,prod
from itertools import combinations,product
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as F
import json,sys

@lru_cache(None)
def shapes(n,k,lo=1):
    if k==0:return ((),) if n==0 else ()
    if k==1:return ((n,),) if n>=lo else ()
    return tuple((i,)+r for i in range(lo,n//k+1) for r in shapes(n-i,k-1,i))

def price(n,D,K,mode='abs',dump=None,verbose=False):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.optimize import linprog
    # All constraints are about the full list of marked coordinates including the empty string.
    d=(n*D.numerator+D.denominator-1)//D.denominator
    grid=[t for k in range(1,K+1) for t in shapes(n,k) if k<K or max(t)<d]
    rows={};rr=[];cc=[];vv=[]
    cap=np.empty(len(grid));co=np.zeros_like(cap);co[0]=-1
    for i,t in enumerate(grid):
        p=prod(factorial(v) for v in Counter(t).values())
        cap[i]=n/(p*prod(t))
        for r in range(len(t)):
            for j,v in Counter(combinations(t,r)).items():
                if sum(j)>n-d:continue
                rr.append(rows.setdefault(j,len(rows)));cc.append(i);vv.append(v)
    A=coo_matrix((vv,(rr,cc)),shape=(len(rows),len(cap))).tocsr()
    lim=[(None,None)]+[(None if mode=='pos' else -c,c) for c in cap[1:]]
    z=linprog(co,A_eq=A,b_eq=np.zeros(len(rows)),bounds=lim,method='highs-ds')
    if not z.success:raise ValueError(z.message)
    sol=-z.fun
    lam=z.eqlin.marginals
    dual=A.T@lam-co
    summary=defaultdict(float);terms=defaultdict(Counter)
    for w,c,t in zip(dual,cap,grid):
        if abs(w)<1e-6:continue
        u=(len(t),sum(q>=d for q in t))
        summary[u]+=c*abs(w)
        terms[u][round(w,5)]+=1
    if verbose:
        for k,v in sorted(summary.items()):
            print(k,v,terms[k].most_common(6),flush=True)
    if dump:
        data=dict(n=n,D=str(D),K=K,d=d,mass=sol,mode=mode,rows=[(k,round(w,12)) for k,w in zip(rows,lam) if abs(w)>1e-8],points=[(t,m/c,round(w,12)) for t,m,c,w in zip(grid,z.x,cap,dual) if abs(w)>1e-8])
        with open(dump,"w") as f:json.dump(data,f)
    return dict(n=n,D=str(D),d=d,K=K,mode=mode,size=[len(rows),len(grid)],max_P=sol,dual=sum(summary.values()),prices={str(k):round(v,10) for k,v in sorted(summary.items())})

if __name__=='__main__':
    for x in sys.argv[1:]:
        n,d,k,m,*s=x.split(':')
        print(json.dumps(price(int(n),F(d),int(k),m,s[0] if s else None,len(s)>0)),flush=True)
