"""Independent arithmetic test of the one-unit corrections in CHAIN.md and SQUARE.md."""
from bisect import bisect_left, bisect_right
from collections import defaultdict, deque
from math import isqrt
import json

def sieve(X):
    s=bytearray(b'\1')*(X+1)
    s[:2]=b'\0\0'
    for v in range(2,isqrt(X)+1):
        if s[v]:
            s[v*v:X+1:v]=b'\0'*((X-v*v)//v+1)
    return s

def boundary_graph(X,N,U,a,b,s):
    low=X//(2*U)+1
    vertices=[p for p in range(low,X//low+1) if s[p]]
    graph=defaultdict(list)
    for p in vertices:
        if p>U: break
        lo=max(bisect_left(vertices,(a+p-1)//p),bisect_right(vertices,p))
        hi=bisect_right(vertices,b//p)
        for q in vertices[lo:hi]:
            if s[N-p*q]:
                graph[p].append(q)
                graph[q].append(p)
    return graph

def odd_walk(graph,U):
    """Shortest odd walk to another large endpoint. Only a lower bound until checked."""
    prev={}
    queue=deque()
    for p in graph:
        if p>U:
            prev[p,0]=None
            queue.append((p,0))
    while queue:
        origin=queue.popleft()
        p,t=origin
        for q in graph[p]:
            successor=(q,1-t)
            if successor in prev: continue
            prev[successor]=origin
            if q>U:
                path=[]
                while successor:
                    path.append(successor[0])
                    successor=prev[successor]
                return path[::-1]
            queue.append(successor)
    return []

def lower(U,a,b):
    lhs,rhs,r=U*U,b,0
    while lhs>=rhs:
        lhs*=a
        rhs*=b
        r+=1
    return 2*r+1

def simple_path(graph,U,walk):
    if not walk: return []
    if len(walk)==len(set(walk)): return walk
    def extend(path,steps):
        for q in graph[path[-1]]:
            if q in path: continue
            if (q>U)!=(steps==1): continue
            if steps==1: return path+[q]
            out=extend(path+[q],steps-1)
            if out: return out
        return []
    for length in range(len(walk)-1,len(walk)+4,2):
        for q in graph:
            if q>U:
                out=extend([q],length)
                if out: return out
    return []

def square(X,N,U,a,b,s):
    def supply(p):
        for r in range(max(U+1,(a+p-1)//p),b//p+1):
            if s[r] and s[N-p*r]: return r
    for p in range(isqrt(U)+1,min(X//(2*U),isqrt(b//3))+1):
        if not s[p]:continue
        u=supply(p)
        if u is None: continue
        for q in range(max(U//p+1,(a+p*p-1)//(p*p)),min(X//(2*U),b//(p*p))+1):
            if q==p or not s[q] or not s[N-p*p*q]:continue
            v=supply(q)
            if v is not None: return [p,q,u,v]

def trial_prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))

def check(N,X,U,a,b,g,positive,negative,ban=False):
    lines=positive+negative
    assert len(lines)==len(set(lines)) and g not in lines
    assert trial_prime(g) and trial_prime(N-g) and a<=g<=b
    assert all(a<=x<=b and X<2*(N-x)<=2*X and trial_prime(N-x) and not trial_prime(x) for x in lines)
    if ban:
        assert all(x%d for x in lines for d in range(X//(2*U)+1,U+1))
    # Recompute on the first endpoint by residue classes and independently by divisibility.
    left=positive+[g]
    right=negative
    assert len(left)==len(right)
    for d in range(1,U+1):
        aa=sum((N-x)%d==N%d for x in left)
        bb=sum((N-x)%d==N%d for x in right)
        assert aa==bb==sum(x%d==0 for x in left)==sum(x%d==0 for x in right)
    return dict(positive_x=positive,negative_x=negative,prime_first_endpoints=[N-x for x in lines],
                prime_to_add=g,verified_coordinates=U)

def run(X,N,U,M,tag):
    s=sieve(X)
    bins=[]
    for i in range(M):
        a=N-X+(2*X-N)*i//M+(1 if i else 0)
        b=N-X+(2*X-N)*(i+1)//M
        G=[x for x in range(a|1,b+1,2) if s[x] and s[N-x]]
        graph=boundary_graph(X,N,U,a,b,s)
        walk=odd_walk(graph,U)
        path=simple_path(graph,U,walk)
        low=lower(U,a,b)
        rec=dict(endpoints_inclusive=[a,b],G=len(G),lower_product=low,
                 shortest_odd_walk=len(walk)-1 if walk else None,
                 bfs_duplicate_physical_rows=bool(walk) and len(set(p*q for p,q in zip(walk,walk[1:])))<len(walk)-1)
        if path:
            products=[p*q for p,q in zip(path,path[1:])]
            assert all(trial_prime(p) for p in path)
            assert len(set(path))==len(path) and min(path[0],path[-1])>U
            assert all(X<2*U*p and p<=U for p in path[1:-1])
            assert len(products)>=low
            rec['chain']=dict(primes=path,rows=len(products),**check(N,X,U,a,b,G[0],products[1::2],products[::2]))
        if rec['bfs_duplicate_physical_rows']:
            rec['rejected_walk']=walk
        p,q,u,v=square(X,N,U,a,b,s)
        assert all(trial_prime(r) for r in (p,q,u,v)) and p!=q and min(u,v)>U
        rec['square']=dict(p=p,q=q,u=u,v=v,**check(N,X,U,a,b,G[0],[p*p*q],[p*u,q*v],ban=True))
        bins.append(rec)
    return dict(X=X,N=N,U=U,bins=M,tag=tag,diagonal_prime=trial_prime(N//2),result=bins)

if __name__=='__main__':
    cases=[(100000,160004,347,2,'repeated edge negative control'),
           (400000,640002,695,2,'odd boxes'),
           (4000000,6400002,2200,2,'sharp lengths'),
           (4000000,6400006,2200,2,'diagonal prime'),
           (8000000,12800010,3100,3,'unseen at selection'),
           (8000000,12800010,3100,5,'same input different bins')]
    print(json.dumps([run(*case) for case in cases],ensure_ascii=False,indent=2))
