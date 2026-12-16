#!/usr/bin/env python3
"""搜尋单边非负半截差分强迫的斜率下界。"""
from functools import lru_cache
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent/"X75"))
from shape_test import partitions
from pathlib import Path
import json


def rows_for(n, K=None):
    m=(n+1)//2
    shapes=[]
    rows=[]
    for k in range(2,min(n,K or n)+1):
        for w in partitions(n,k):
            b=[1]+[0]*(m-1)
            for i in w:
                if i>=m: break
                for l in range(m-1,i-1,-1):
                    b[l]-=b[l-i]
            shapes.append(w)
            rows.append(b)
    return shapes, np.array(rows,dtype=float)


def solve(n,K=None,show=False):
    shapes,A=rows_for(n,K)
    scores=-np.eye(A.shape[1]-1)[0]
    res=linprog(scores,A_ub=-A[:,1:],b_ub=A[:,0],bounds=(None,None),method='highs')
    if not res.success:
        print(n,K,res.status,res.message,flush=True)
        return
    slope=(1-res.x[0])*n/2
    ids=np.nonzero(-res.ineqlin.marginals>1e-9)[0]
    supp=[(shapes[i],-res.ineqlin.marginals[i]) for i in ids]
    print(n,K,len(shapes),slope,len(supp),flush=True)
    if show:
        print([str(Fraction(x).limit_denominator(1000000)) for x in res.x])
        print([(a,str(Fraction(b).limit_denominator(1000000))) for a,b in supp])
    return dict(n=n,K=K,slope=slope,weights=res.x.tolist(),support=supp)

if __name__=='__main__':
    out=[]
    for n in range(4,41):
        out.append(solve(n,show=(n<=15 or n in [20,24,30,36])))
    Path('cost_search.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
