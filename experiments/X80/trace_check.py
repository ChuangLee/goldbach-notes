"""半长常数、有限置换的低层正交投影以及一维方程。只用标准库。"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from functools import lru_cache
from math import factorial, comb, gcd, sqrt, prod, fsum
from pathlib import Path
from hashlib import sha256
import sys,json

ROOT=Path(__file__).resolve().parent

def constant(terms=40000, scale=10**22):
    # λ_m has sign (-1)^(m+1) and modulus 1/(m(m+1)).
    assert terms%2==0
    def numerator(m):return (2*m+1)*(1 if m%2 else -1)
    def denominator(m):
        n=m*(m+1)
        return n*(n-(1 if m%2 else -1))
    acc=sum(scale*numerator(m)//denominator(m) for m in range(1,terms+1))
    hi=acc+terms+scale*numerator(terms+1)//denominator(terms+1)+1
    return dict(terms=terms,integer_lower=acc,integer_upper=hi,denominator=scale,
                lower=acc/scale,upper=hi/scale)

@lru_cache(None)
def partitions(n,maximum):
    if n==0:return ((),)
    return tuple((i,)+tail for i in range(min(n,maximum),0,-1)
                    for tail in partitions(n-i,i))

def subs(p):
    counts=sorted(Counter(p).items(),reverse=True)
    for a in product(*(range(c+1) for _,c in counts)):
        left=tuple(i for (i,c),v in zip(counts,a) for _ in range(v))
        right=tuple(i for (i,c),v in zip(counts,a) for _ in range(c-v))
        mul=prod(comb(c,v) for (i,c),v in zip(counts,a))
        yield left,right,mul

@lru_cache(None)
def hook(p,j):
    return sum((-1)**len(s)*m for s,t,m in subs(p) if sum(s)<=j)

def packet(p,q,c,d,parts):
    a,b=q+d+1,q+c+1
    return [sum(mult*((hook(s,d)*hook(t,c) if sum(s)==a else 0)
                    -(hook(s,c)*hook(t,d) if sum(s)==b else 0))
                    for s,t,mult in subs(pt))
            for pt in parts]

def finite(n):
    # Exact integer orthogonalization, one basis vector per accepted short-label column.
    parts=partitions(n,n)
    ids=[i for i,p in enumerate(parts) if len(p)<=2]
    wt=[factorial(n)//(prod(p)*prod(factorial(v) for v in Counter(p).values()))
          for p in parts]
    assert sum(wt)==factorial(n)
    def dot(x,y):return sum(a*b*t for a,b,t in zip(x,y,wt))
    raw={p:[0]*len(parts) for r in range(n) for p in partitions(r,r)}
    for i,pt in enumerate(parts):
        for s,t,mul in subs(pt):
            if t:raw[s][i]=mul
    eig=[(j,[hook(p,j) for p in parts]) for j in range(n)]
    for p in range(1,n):
        for q in range(p):
            for d in range(n//2+1):
                c=n-2-p-q-d
                if c>d:eig.append((n-1-p,packet(p,q,c,d,parts)))
    for a,(r,h) in enumerate(eig):
        assert dot(h,h)==factorial(n)
        assert all(dot(h,u)==0 for _,u in eig[:a])
        assert all(dot(h,v)==0 for s,v in raw.items() if sum(s)<r)
    schur=[[0]*len(ids) for _ in ids]
    direct=[[Q(0)]*len(ids) for _ in ids]
    orth=[]
    ranks=[]
    digest=sha256()
    for r in range(n):
        for s,h in eig:
            if s!=r:continue
            for i,a in enumerate(ids):
                for j,b in enumerate(ids):
                    schur[i][j]+=h[a]*h[b]
        for s,v0 in raw.items():
            if sum(s)!=r:continue
            v=v0[:]
            for u,norm in orth:
                c=dot(u,v)
                if not c:continue
                v=[t*norm-c*w for t,w in zip(v,u)]
                den=gcd(*v)
                if den:v=[t//den for t in v]
            norm=dot(v,v)
            if norm==0:continue
            orth.append((v,norm))
            for i,a in enumerate(ids):
                for j,b in enumerate(ids):
                    direct[i][j]+=Q(v[a]*v[b]*factorial(n),norm)
        assert direct==schur,(n,r)
        digest.update(repr(schur).encode())
        ranks.append(len(orth))
    assert ranks[-1]==len(parts)
    return dict(n=n,partitions=len(parts),tests=len(raw),ranks=ranks,
                low_rows=len(ids),rank_two=len(eig)-n,hash=digest.hexdigest())

def solve(theta,n):
    # Midpoint rule with the diagonal from the exact continuous integral.
    # The numeric values are illustrations. The proof uses no floating point cutoffs.
    t=[(i+.5)/(2*n) for i in range(n)]
    step=1/(2*n)
    b=1-theta
    m=[min(b,x) for x in t]
    def kernel(i,j):
        x,y=sorted((t[i],t[j]))
        W=min(x,max(0.,y-b))+min(x,1-y-b)
        return x+max(0.,x-b)-m[i]*m[j]/theta-W
    mat=[[step*kernel(i,j) for j in range(i+1)] for i in range(n)]
    for i,x in enumerate(t):mat[i][i]+=x*(1-x)-b*m[i]
    L=[[] for _ in t]
    rhs=[]
    for i in range(n):
        for j in range(i+1):
            value=mat[i][j]-fsum(x*y for x,y in zip(L[i],L[j]))
            L[i].append(sqrt(value) if i==j else value/L[j][j])
        rhs.append((m[i]-fsum(x*y for x,y in zip(L[i],rhs)))/L[i][i])
    d=1/theta-1+step*fsum(x*x for x in rhs)/theta**2
    assert 1/theta-1<=d<=1/(2*theta-1)-1
    return round(d,9)

def run():
    ts=[Q(17,33),Q(11,20),Q(3,5),Q(2,3),Q(3,4),Q(9,10)]
    return dict(constant=constant(),finite=[finite(n) for n in (3,4,5,6,8,10,12)],
                midpoint={str(t):[solve(float(t),n) for n in (66,132)] for t in ts},
                midpoint_N=[66,132])
if __name__=='__main__':
    if not __debug__:raise SystemExit("请启用 Python 默认断言")
    out=run()
    dest=ROOT/'trace_check.json'
    if '--verify' in sys.argv:
        assert json.loads(dest.read_text())==out
    else:dest.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
