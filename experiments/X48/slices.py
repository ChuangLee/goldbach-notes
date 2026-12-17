"""Exact min-cost certificate for three two-dimensional projections, one axis binary."""
from collections import Counter
from itertools import product
from math import isqrt,gcd
from hashlib import sha256
from tri import Sample, hist, fold, examine
import json


def cell_cost(z,t,c0,c1):
    return max(0,z-c0)+max(0,t-z-c1)


def solve(H,C,M,b,c):
    # Cells are indexed by a binary coordinate then (i,j).
    # Initialize at true label counts. Cancel integral negative cycles in the
    # bipartite residual graph. The final distances are a dual certificate.
    v={}; cost={}; low={}; high={}
    for i,j in product(range(b),range(c)):
        t=H[0,i,j]+H[1,i,j]
        v[i,j]=H[0,i,j]
        low[i,j]=max(0,t-M[1,i,j])
        high[i,j]=min(t,M[0,i,j])
        cost[i,j]=(t,C[0,i,j],C[1,i,j])
    size=b+c
    steps=0
    while True:
        edges=[]
        for (i,j),x in v.items():
            price=cell_cost(x,*cost[i,j])
            if x<high[i,j]:edges.append((i,j+b,cell_cost(x+1,*cost[i,j])-price,(i,j),1))
            if x>low[i,j]:edges.append((j+b,i,cell_cost(x-1,*cost[i,j])-price,(i,j),-1))
        pi=[0]*size
        back={}
        for _ in range(size):
            y=None
            for e in edges:
                u,w,a,ij,d=e
                if pi[w]>pi[u]+a:
                    pi[w]=pi[u]+a;back[w]=e;y=w
            if y is None:break
        if y is None:break
        for _ in range(size):y=back[y][0]
        root=y
        total=0
        while True:
            u,w,a,ij,d=back[y]
            total+=a
            v[ij]+=d
            y=u
            if y==root:break
        assert total<0
        steps+=1
    out={}
    primal=dual=0
    for (i,j),x in v.items():
        out[0,i,j]=x
        out[1,i,j]=cost[i,j][0]-x
        primal+=cell_cost(x,*cost[i,j])
        coeff=pi[i]-pi[b+j]
        dual+=min(cell_cost(z,*cost[i,j])+coeff*z for z in range(low[i,j],high[i,j]+1))
        dual-=coeff*H[0,i,j]
    assert primal==dual
    return out,primal,pi,steps


def solve_all(s,g,b=3,c=5):
    assert gcd(2*b,c)==gcd(2,b)==1
    Q=[2*b*g,b*c*g,2*c*g];h=2*b*c*g
    out=s.p[:]
    cert=[]
    score=steps=0
    for idx,band in enumerate(s.bands):
        H,C=hist(band,s,h)
        M=Counter(x%h for x in band)
        V=[0]*h
        for r in range(g):
            src={(u%2,u%b,u%c):r+g*u for u in range(2*b*c)}
            a,d,m=({k:f[j] for k,j in src.items()} for f in (H,C,M))
            q,price,pi,it=solve(a,d,m,b,c)
            if price:
                cert.append(dict(band=idx,base=r,price=price,potential=pi,
                                 first_slice=[q[0,i,j] for i,j in product(range(b),range(c))]))
            steps+=it
            score+=price
            for k,j in src.items():V[j]=q[k]
        for q in Q:assert fold(V,q)==fold(H,q)
        for wanted in [0,1]:
            for x in band:
                if s.p[x]!=wanted:continue
                out[s.n-x]=int(V[x%h]>0)
                V[x%h]-=out[s.n-x]
        assert not any(V)
        obs=Counter()
        for x in band:
            for q in Q:obs[q,x%q]+=out[s.n-x]-s.p[s.n-x]
        assert not +obs and not -obs
    assert sum(out[x]*out[s.n-x] for x in range(isqrt(s.n)+1,s.n//2))==score
    return dict(minimum=score,negative_cycles=steps,certificates=cert,
                sha256=sha256(out).hexdigest())


if __name__=='__main__':
    s=Sample(262322,8)
    print(json.dumps(dict(reports=examine(s,[324,810,540]),all_three=solve_all(s,54)),indent=2))
