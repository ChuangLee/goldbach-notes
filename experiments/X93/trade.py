"""A small exact trade on physical shape cells shared by all instruments.

A row is a list of factor lengths with common denominator N. These are
synthetic shapes. The two bags are the positive and negative coefficients.
All small kernels have cutoff strictly below 1/N. A coarse slot has to
have length at least 10/N, so two small pieces cannot fill one on their own.
"""
from itertools import product
from collections import Counter
from math import prod
import json
from graph import edges
N=10000
E=((1,0),(0,1),(0,0))
def add(*v):return tuple(map(sum,zip(*v)))
def mul(c,v):return tuple(c*a for a in v)
def terms(j,small=0):
    l,p=sorted(set(range(3))-{j})
    if small:
        # P_j shifted back by delta_0 in slot j.
        for q,v,c in ((2,E[2],1),(1,E[l],-1),(1,E[p],-1),(0,add(E[l],E[p]),1)):
            yield add(v,mul(-small,E[j])),(small+q,),c
    else:
        # G_j
        for u,v,c in ((j,j,1),(j,l,-1),(j,p,-1),(l,p,1)):
            yield add(E[u],E[v]),(),c
def trade(base):
    L=Counter()
    for a,b in product((0,1),repeat=2):
        for u,s,c in terms(1,4*a):
            for v,t,d in terms(2,b):
                x,y=add(base[:2],u,v)
                z=N-x-y-sum(s+t)
                assert 10<x<y<z<N//2
                q=tuple(sorted(s+t+(x,y,z)))
                L[q]+=(-1)**(a+b)*c*d
    return {q:w for q,w in sorted(L.items()) if w}
def project(q,minimum):
    # Enumerate every assignment by its unlabeled partition. Sorting its
    # three distinct sums recovers exactly one labeling a<s<r.
    hist=Counter()
    for p in product(range(3),repeat=len(q)):
        if p[0]!=0 or 1 not in p or 2 not in p or p.index(1)>p.index(2):continue
        a=sorted((sum(v for v,b in zip(q,p) if b==i), p.count(i)) for i in range(3))
        t=tuple(x[0] for x in a)
        if not minimum<=t[0]<t[1]<t[2]<N//2:continue
        locked=sum(1<<i for i,e in enumerate(a) if e[1]==1)
        for mask in range(8):
            if mask&locked==mask:hist[(t,mask)]+=1
    return hist
def verify(base,dump):
    L=trade(base)
    A,B=Counter(),Counter()
    for q,w in L.items():
        for k,x in project(q,10).items():
            (A if w>0 else B)[k]+=x*abs(w)
    allowed=(0,1,2,3,4,5)
    K=set(A)|set(B)
    assert all(A[k]==B[k] for k in K if k[1] in allowed)
    # The exact differences of both missing instruments equal the low layer.
    assert all(A[k]-B[k]==L.get(k[0],0) for k in K if k[1] not in allowed)
    ts=sorted({t for t,m in K})
    escaped=[(q,w) for q,w in L.items() if len(q)==3]
    assert escaped
    # Full AA, AB, BA, BB are feasible at every active observed cell.
    assert all({'AA','AB','BA','BB'}<=set(edges(t,u)) for t,u in product(ts,repeat=2))
    counts={k:sum(v for q,v in L.items() if len(q)==k and v>0) for k in (3,4,5)}
    assert all(sum(v for q,v in L.items() if len(q)==k)==0 for k in counts)
    small=Counter()
    for q,w in L.items():
        for k,x in project(q,1).items():small[k]+=w*x
    leaks=[(t,m,d) for (t,m),d in sorted(small.items()) if m in allowed and d]
    out=dict(base=base,N=N,minimum=10,spots=len(L),positive_per_layer=counts,
             mass_each_bag=sum(counts.values()),slots=len(ts),allowed_columns=sum(k[1] in allowed for k in K),
             missing_s_r_response=escaped,leaks_at_minimum_one=len(leaks),first_leak=(leaks or [None])[0])
    if dump:out['signed_shapes']=list(L.items())
    return out
if __name__=='__main__':
    results=[verify((200,4870,4930),True),verify((150,4910,4940),False),verify((110,4893,4997),False)]
    assert [r['leaks_at_minimum_one'] for r in results]==[0,0,8]
    print(json.dumps(results,indent=2))
