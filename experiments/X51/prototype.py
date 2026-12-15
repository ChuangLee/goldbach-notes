"""Find a sparse integer address set supporting two independent changes."""
from math import gcd,isqrt,prod
from collections import defaultdict
from itertools import combinations
from zero import transfer


def cycles(rows,N):
    S=isqrt(N)
    adj=defaultdict(set)
    for p,r in rows:
        if len(r)==2 and r[1]<=S:
            a,b=r
            adj[a].add(b)
            adj[b].add(a)
    ends=[]
    for s in sorted(adj):
        for t in sorted(q for q in adj[s] if q>s):
            for m in sorted(adj[s]&adj[t]):
                ends.append((s,m,t))
    for a,b,c in ends:
        for d,e,f in ends:
            if a>=d or len({a,b,c,d,e,f})<6:
                continue
            if a in adj[f] and c in adj[d]:
                yield a,b,c,d,e,f
            elif a in adj[d] and c in adj[f]:
                yield a,b,c,f,e,d


def create(N):
    rows=list(transfer.addresses(N))
    cyc=next(cycles(rows,N),None)
    if not cyc:
        return None
    a,b,c,d,e,f=cyc
    S=isqrt(N)
    trio=[]
    q2=defaultdict(list)
    big=[]
    for p,r in rows:
        if set(r)&set(cyc):
            continue
        n=N-p
        if len(r)==1:
            big.append(n)
        if len(r)==2 and r[1]>S and r[0]<S:
            q2[r[0]].append(r[1])
        if len(r)==3 and r[0]*r[1]>S:
            trio.append(r)
    if len(big)<2:
        return None
    for u,v,w in trio:
        if not all(q2[z] for z in (u,v,w)):
            continue
        x=q2[u][0]
        y=next((l for l in q2[v] if l!=x),None)
        z=next((l for l in q2[w] if l not in (x,y)),None)
        if not y or not z:
            continue
        # No new probe or unobserved answer was used to choose the seed.
        C=[a*b,b*c,d*e,e*f]
        return dict(N=N,common=C,
             first=[a*c,d*f,u*v*w,*big[:2]],second=[c*d,f*a,u*x,v*y,w*z],
             switches=[list(cyc),[u,v,w]])
    return None


if __name__=='__main__':
    for N in [262144,1048578,2097152,4194304,8388608,16777216]:
        k=create(N)
        print(N,k,flush=True)
