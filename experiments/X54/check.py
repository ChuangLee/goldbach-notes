"""X54. Standard Python only. A path certificate and a cut in the same real graph."""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, deque
from math import exp, floor, isqrt, log, sqrt
from pathlib import Path
import json, sys

def primes(X):
    table=bytearray(b'\1')*((X+1)//2)
    table[0]=0
    for p in range(3,isqrt(X)+1,2):
        if table[p//2]:
            j=p*p//2
            table[j::p]=bytes((len(table)-1-j)//p+1)
    return lambda n: n==2 or (n>=3 and n%2 and bool(table[n//2]))

def grid(X,N,U,isprime):
    a,b=.67*X,.98*X
    h=log(b/a)/2
    for sign in (-1,1):
        D=sqrt(b*exp(-h/2))*exp(sign*h/8)
        r=log(U/D)/h
        if abs(r-round(r))>3/32:
            break
    else:
        raise AssertionError('phase gap')
    k=floor(r)+1
    layers=[]
    for j in range(k,-k-1,-1):
        for v in (j+1/16,-j-1/16):
            lo,hi=D*exp((v-1/32)*h),D*exp((v+1/32)*h)
            layers.append([p for p in range(floor(lo)+1,floor(hi)+1) if p<hi and isprime(p)])
    assert len(set(sum(layers,[])))==sum(map(len,layers))
    assert all(p>U for p in layers[0]+layers[-1])
    assert all(p<=U for x in layers[1:-1] for p in x)
    arcsets=[[(p,q) for p in A for q in B if isprime(N-p*q)]
             for A,B in zip(layers,layers[1:])]
    info=dict(phase=sign,k=k,layer_sizes=list(map(len,layers)),arc_counts=list(map(len,arcsets)))
    return layers[0],layers[-1],sum(arcsets,[]),info

def loose(X,N,U,isprime):
    # The same monotone motion with wider intervals. Each prime has a fixed role.
    a,b=67*X//100,98*X//100
    values=[p for p in range(a//U+1,2*U+1) if isprime(p)]
    def A(p):
        return ((p*2654435761)>>31)&1
    start=[p for p in values if p>U and A(p)]
    end=[p for p in values if p>U and not A(p)]
    arcs=[]
    for i,p in enumerate(values):
        if p*p>=b:
            break
        lo=max(i+1,bisect_right(values,a//p))
        hi=bisect_left(values,(b-1)//p+1)
        for q in values[lo:hi]:
            if A(p)==A(q) or not isprime(N-p*q):
                continue
            u,v=(p,q) if A(p) else (q,p)
            if (p*q)**2>=a*b and (u<=U or v<=U):
                arcs.append((u,v))
            elif (p*q)**2<a*b and max(u,v)<=U:
                arcs.append((v,u))
    return start,end,arcs,dict(end_counts=[len(start),len(end)],arcs=len(arcs))

def flow(edges):
    adj=defaultdict(list)
    cap={}
    for u,v in edges:
        assert (u,v) not in cap
        cap[u,v],cap[v,u]=1,0
        adj[u].append(v)
        adj[v].append(u)
    while True:
        dist={0:0}
        queue=deque([0])
        while queue:
            u=queue.popleft()
            for v in adj[u]:
                if cap[u,v] and v not in dist:
                    dist[v]=dist[u]+1
                    queue.append(v)
        if -1 not in dist:
            break
        ptr=Counter()
        def aug(u):
            if u==-1:
                return True
            while ptr[u]<len(adj[u]):
                v=adj[u][ptr[u]]
                ptr[u]+=1
                if cap[u,v] and dist.get(v)==dist[u]+1 and aug(v):
                    cap[u,v],cap[v,u]=0,1
                    return True
            return False
        while aug(0):
            pass
    used=defaultdict(list)
    for u,v in edges:
        if not cap[u,v]:
            used[u].append(v)
    paths=[]
    while used[0]:
        p=[used[0].pop()]
        while True:
            v=used[p[-1]].pop()
            if v==-1:
                break
            p.append(v)
        paths.append(p)
    return paths,sorted(dist)

def inspect(spec,isprime,cert=None):
    mode,X,N,U=spec
    S,T,E,info={'grid':grid,'loose':loose}[mode](X,N,U,isprime)
    edges=E+[(0,p) for p in S]+[(q,-1) for q in T]
    if cert is None:
        paths,cut=flow(edges)
        gold=[]
        x=67*X//100+1
        while len(gold)<len(paths):
            if isprime(x) and isprime(N-x):
                gold.append(x)
            x+=2
        cert=dict(spec=spec,paths=paths,prime_rows=gold,cut_source=cut)
    paths,cut,gold=cert['paths'],set(cert['cut_source']),cert['prime_rows']
    assert 0 in cut and -1 not in cut
    crossing=[(u,v) for u,v in edges if u in cut and v not in cut]
    assert len(crossing)==len(paths)==len(gold)
    edge_set=set(edges)
    used=set()
    endpts=set()
    high=defaultdict(set)
    low=defaultdict(list)
    target=[]
    for i,(P,g) in enumerate(zip(paths,gold)):
        assert P[0]>U and P[-1]>U and max(P[1:-1])<=U
        assert len(P)%2==0 and len(P)==len(set(P))
        assert not ({P[0],P[-1]}&endpts)
        endpts.update([P[0],P[-1]])
        assert (0,P[0]) in edge_set and (P[-1],-1) in edge_set
        small=Counter()
        for j,(p,q) in enumerate(zip(P,P[1:])):
            assert (p,q) in edge_set and isprime(p) and isprime(q)
            x=p*q
            assert 67*X<100*x<98*X and isprime(N-x) and x not in used
            used.add(x)
            w=-1 if j%2==0 else 1
            for d in (1,p,q,x):
                if d<=U:
                    small[d]+=w
                    if d>1:
                        low[d].append((x,i,w))
                else:
                    high[d].add(i)
        assert 67*X<100*g<98*X and g>U and isprime(g) and isprime(N-g) and g not in used
        used.add(g)
        high[g].add(i)
        small[1]+=1
        assert all(v==0 for v in small.values())
        target.append(g)
    assert all(len(a)==1 for a in high.values())
    # Counterexample when low d gets paid prefix access.
    hit=[0,None,None]
    for d,items in low.items():
        active=set()
        for x,i,w in sorted(items):
            active.symmetric_difference_update([i])
            if len(active)>hit[0]:
                hit=[len(active),d,x]
        assert not active
    info.update(flow=len(paths),cut_capacity=len(crossing),support_rows=len(used),
                endpoints=len(endpts),lengths=dict(sorted(Counter(str(len(p)-1) for p in paths).items())),
                free_count_residual=0,max_paid_hits=max(map(len,high.values()),default=0),
                low_prefix_counterexample=hit)
    if 'checks' in cert:
        assert cert['checks']==info
    cert['checks']=info
    return cert

CASES=[
    ['grid',100000000,150150000,11000],
    ['grid',100000000,150150000,15500],
    ['grid',100000000,160000002,15500],
    ['grid',100000000,150150000,294706],
    ['loose',100000000,150150000,294706],
    ['loose',10000000,15015000,38493],
    ['loose',10000000,16216200,38493],
]
if __name__=='__main__':
    target=Path(__file__).with_name('cuts.json')
    verify='--verify' in sys.argv
    rows=json.loads(target.read_text()) if verify else [None]*len(CASES)
    assert len(rows)==len(CASES)
    cache={}
    for i,spec in enumerate(CASES):
        X=spec[1]
        if X not in cache:
            cache[X]=primes(X)
        if verify:
            assert rows[i]['spec']==spec
        rows[i]=inspect(spec,cache[X],rows[i])
        print(spec,rows[i]['checks'])
    if not verify:
        target.write_text(json.dumps(rows,separators=(',',':'))+'\n')
