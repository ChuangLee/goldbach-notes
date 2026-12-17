"""Genuine cells. Integral two-report certificates and three-report obstruction."""
from collections import Counter,deque
from itertools import combinations
from math import prod, gcd, lcm, isqrt
from hashlib import sha256
import json
import sys
from anchor import Sample, algebra


def hist(band,s,h):
    H=[0]*h; C=[0]*h
    for x in band:
        H[x%h]+=s.p[s.n-x]
        C[x%h]+=1-s.p[x]
    return H,C


def fold(v,q):
    return [sum(v[j::q]) for j in range(q)]


def flow(H,C,p,q):
    h=lcm(p,q)
    assert len(H)==h
    R=fold(H,p); T=fold(H,q)
    src=p+q;dst=src+1
    adj=[[] for _ in range(dst+1)]
    def add(i,j,r):
        adj[i].append([j,r,len(adj[j])])
        adj[j].append([i,0,len(adj[i])-1])
        return adj[i][-1]
    arcs=[add(k%p,p+k%q,c) for k,c in enumerate(C)]
    for i,u in enumerate(R): add(src,i,u)
    for j,v in enumerate(T): add(p+j,dst,v)
    def push(i,r):
        if i==dst: return r
        while idx[i]<len(adj[i]):
            e=adj[i][idx[i]]
            j,c,k=e
            if c and D[j]==D[i]+1:
                a=push(j,min(c,r))
                if a:
                    e[1]-=a
                    adj[j][k][1]+=a
                    return a
            idx[i]+=1
        return 0
    total=0
    while True:
        D=[-1]*len(adj)
        D[src]=0
        bfs=deque([src])
        while bfs:
            i=bfs.popleft()
            for j,c,k in adj[i]:
                if c and D[j]<0:
                    D[j]=D[i]+1
                    bfs.append(j)
        if D[dst]<0:break
        idx=[0]*len(adj)
        while True:
            a=push(src,sum(R))
            if not a:break
            total+=a
    if total!=sum(R):
        I=[i for i in range(p) if D[i]>=0]
        J=[j for j in range(q) if D[p+j]<0]
        price=sum(R[i] for i in I)+sum(T[j] for j in J)-sum(R)
        price-=sum(C[x] for x in range(h) if x%p in I and x%q in J)
        assert price==sum(R)-total
        return None,[p,q,I,J,price]
    F=[c-e[1] for c,e in zip(C,arcs)]
    assert fold(F,p)==R and fold(F,q)==T and all(0<=x<=c for x,c in zip(F,C))
    return F,None


def triple(H,C,Q):
    h=lcm(*Q)
    R={q:fold(H,q) for q in Q}
    if any(c<r for q in Q for c,r in zip(fold(C,q),R[q])): return 'single'
    for q in Q:
        a,b=[p for p in Q if p!=q]
        for i,r in enumerate(R[q]):
            if not r:continue
            cap=sum(min(C[j],R[a][j%a],R[b][j%b]) for j in range(i,h,q))
            if cap<r:
                cols=[[j,C[j],R[a][j%a],R[b][j%b]] for j in range(i,h,q)]
                return dict(report=q,residue=i,others=[a,b],required=r,upper=cap,terms=cols)
    return None


def examine(s,Q,require_new=True):
    h=lcm(*Q)
    assert all(lcm(p,q)==h for p,q in combinations(Q,2))
    tab=[hist(band,s,h) for band in s.bands]
    triple_witness=None
    for i,(H,C) in enumerate(tab):
        v=triple(H,C,Q)
        if v=='single':return None
        if v and triple_witness is None:
            triple_witness=dict(band=i,**v)
    if not triple_witness and require_new:return None
    certs=[]
    for p,q in combinations(Q,2):
        out=s.p[:]
        for i,(H,C) in enumerate(tab):
            F,cut=flow(H,C,p,q)
            if F is None:
                return None if require_new else dict(N=s.n,k=s.k,Q=Q,band=i,cut=cut)
            for x in s.bands[i]:
                out[s.n-x]=int(not s.p[x] and F[x%h]>0)
                F[x%h]-=out[s.n-x]
            assert not any(F)
            actual=Counter()
            for x in s.bands[i]:
                t=out[s.n-x]-s.p[s.n-x]
                actual[p,x%p]+=t
                actual[q,x%q]+=t
            assert not +actual and not -actual
        assert not any(out[x] and out[s.n-x] for x in range(isqrt(s.n)+1,s.n//2))
        certs.append([p,q,sha256(out).hexdigest()])
    return dict(N=s.n,k=s.k,Q=Q,h=h,true=s.real,halves=certs,
                full_min=sum(max(r-c,0) for H,C in tab for r,c in zip(H,C)),
                three=triple_witness)


def search_tri():
    cands=[2,3,4,5,7,8,9,11,13,16,17,19,23,25]
    cases=sorted([u for u in combinations(cands,3) if prod(u)==lcm(*u) and prod(u)<1800],key=prod)
    cnt=0
    for i in range(250):
        n=65536+i*2
        for k in [6,8]:
            s=Sample(n,k)
            for a,b,c in cases:
                Q=[a*b,b*c,c*a]
                cnt+=1
                v=examine(s,Q)
                if v:return dict(scanned=cnt,case=v)
    return dict(scanned=cnt,case=None)


def shared():
    count=0
    for e in [17,16,18]:
        for i in range(200):
            for k in (6,8):
                s=Sample(2**e+2*i,k)
                # The original scan revisits a few even factors.
                for g in [*range(30,181,30),*range(2,90,2)]:
                    count+=1
                    Q=[6*g,15*g,10*g]
                    w=triple(*hist(s.bands[1],s,30*g),Q)
                    if not w or w=='single':continue
                    u=examine(s,Q)
                    if u:return dict(scanned=count,case=u)
    return dict(scanned=count,case=None)


def run():
    frozen=[]
    for k,Q in [(8,[35,119,85]),(6,[45,99,55])]:
        for i in range(11):
            s=Sample(1048578+2*i,k)
            frozen.append(s.compare(Q))
    failure=[]
    for k,Q in [(8,[77,187,119]),(6,[99,143,117])]:
        s=Sample(1048578,k)
        failure.append(dict(first=s.compare(Q),check=examine(s,Q,False),retry=s.compare(Q,4096)))
    first=Sample(1048578,8).compare([63,117,91])
    assert len(first['moves'])<first['full_min']
    return dict(algebra=algebra(),holdout=frozen,exhausted=failure,multi=first)


if __name__=='__main__':
    if '--search' in sys.argv:print(json.dumps(dict(first=search_tri(),shared=shared()),indent=2))
    else:print(json.dumps(run(),indent=2))
