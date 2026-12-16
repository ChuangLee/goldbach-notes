"""python3.11 -B verify.py ../main/grid.py  (or a copy of grid.py)."""
from fractions import Fraction as Q
from itertools import product, combinations, permutations
import json
from math import prod
import runpy
import sys


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def minor(A, S):
    ans = (0,0)
    for t in permutations(S):
        inv = sum(i > j for i,j in combinations(t,2))
        v = ((-1)**inv, 0)
        for i,j in zip(S,t):
            v = times(v,A[i][j])
        ans = plus(ans, v)
    assert ans[1]==0
    return ans[0]


def psd_rank(cell):
    a,b,c,x,y,u,v,s,t=cell
    A = [[(a,0),(x,-y),(u,-v)],[(x,y),(b,0),(s,t)],[(u,v),(s,-t),(c,0)]]
    ds = [(k,minor(A,S)) for k in (1,2,3) for S in combinations(range(3),k)]
    assert all(d>=0 for k,d in ds)
    return max(k for k,d in ds if d)


def determinant(A):
    A = [list(map(Q,row)) for row in A]
    sign = 1
    for i in range(len(A)):
        j = next(j for j in range(i,len(A)) if A[j][i])
        if i!=j:
            sign=-sign
            A[i],A[j]=A[j],A[i]
        for j in range(i+1,len(A)):
            k=A[j][i]/A[i][i]
            A[j] = [x-k*y for x,y in zip(A[j],A[i])]
    return sign*prod(A[i][i] for i in range(len(A)))


def grid(path):
    d = runpy.run_path(path)
    rows, cols = d['ROWS'], d['COLS']
    assert rows[0]==cols[0]
    C=[[tuple(x+y-a for x,y,a in zip(r,c,rows[0])) for c in cols] for r in rows]
    assert all(m[0]==1 for row in C for m in row)
    ranks=[[psd_rank(m) for m in row] for row in C]
    assert ranks==[[1]*3+[2]*2]*2+[[2]*5]*3
    det=determinant([*rows,*cols[1:]])
    assert det
    return dict(border_det=str(det),ranks=ranks,minor_count=7*25)


def trace_4(p):
    # Real coordinates a,b,Re z,Im z for Hermitian [[a,z],[z*,b]].
    X=[(1,4,2,0),(1,4,-2,0),(1,4,0,2),(3,2,0,0)]
    X=[[Q(x,5) for x in v] for v in X]
    if p==2:
        X[2]=[Q(x,25) for x in (11,14,0,8)]
    H=(Q(1,5),Q(-2,5),0,0)
    def rank(x):
        a,b,re,im=x
        det=a*b-re*re-im*im
        assert min(a,b,det)>=0 and a+b>0
        return 1+int(det>0)
    assert all(a+b==1 for a,b,*rest in X)
    r=[rank(x) for x in X]
    assert r.count(1)==p
    assert all(rank([a+b for a,b in zip(x,H)])==1 for x in X)
    det=determinant(X)
    assert det
    return dict(first_column_ranks=r,first_column_det=str(det),later_columns=[2]*4)


def discrete():
    # Count the boundary branches used in review.md, not all PSD matrices.
    cases = set()
    examples=0
    for m,n in product(range(5,26),repeat=2):
        if m+n<12: continue
        for p in range(2,7):
            for w in range(1,4):
                for v in range(2,6-w):
                    if p>=5 and (w,v)!=(2,3): continue
                    r=m-w
                    assert r>=1
                    if r<=p-2:
                        assert r>=2
                        assert p-2-(r-2)<n-v
                        assert (p-2)//r==1
                    if 2*(n-v)<=p-2:
                        assert (p,n,v,w) in {(4,5,4,1),(6,5,3,2)}
                        assert (p-2)//(n-v)==2
                        cases.add((p,n,v,w))
                    examples+=1
    return dict(branches=examples,two_exceptions=sorted(cases))


if __name__=='__main__':
    print(json.dumps(dict(fixed=grid(sys.argv[1]),trace_4=[trace_4(2),trace_4(3)],
                          trace_bound=discrete()), indent=2))
