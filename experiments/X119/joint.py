"""X119. One unknown permutation of all the labels, shared across slots.
Check alternating tests by stabilizer orbit counts, then audit selected price
regimes by a separate enumeration of all sign-conditioned partial transcripts.
"""
from collections import Counter
from itertools import permutations, combinations
import json


def affine(p):
    return tuple(tuple((a*i+b)%p for i in range(p))
                 for a in range(1,p) for b in range(p))


def sign(v):
    return (-1)**sum(a>b for a,b in combinations(v,2))


def alternating(G,pinned):
    """Dimensions of invariant exterior powers of 1-perp, without matrices."""
    n=len(G[0])
    R=sorted(set(range(n))-set(pinned))
    H=[g for g in G if all(g[i]==i for i in pinned)]
    w=[1]
    for r in range(1,len(R)):
        seen=set()
        oriented=0
        for I in combinations(R,r):
            if I in seen:
                continue
            positive=True
            for h in H:
                values=tuple(h[i] for i in I)
                key=tuple(sorted(values))
                seen.add(key)
                if key==I and sign(values)==-1:
                    positive=False
            oriented+=int(positive)
        w.append(oriented-w[-1])
        assert w[-1]>=0
    return w


def threshold(G):
    n=len(G[0])
    for r in range(1,n):
        seen={g[:r] for g in G}
        if any(t not in seen for t in permutations(range(n),r)):
            return r
    return None


def survey(G):
    n=len(G[0])
    rows=[]
    for l in range(n-1):
        seen=set()
        for C in combinations(range(n),l):
            if C in seen:
                continue
            seen.update(tuple(sorted(g[i] for i in C)) for g in G)
            w=alternating(G,C)[1:]
            rows.append(dict(C=C,w=w))
    return dict(n=n,order=len(G),first_relation=threshold(G),exterior=rows)


def by_cost(s,a,b,overlap=True):
    candidates=[]
    for e in s["exterior"]:
        l=len(e["C"])
        if l and not overlap:
            continue
        for r,v in enumerate(e["w"],1):
            if v and (a-b)*r>b*l:
                candidates.append((l+r,l,r))
    return min(candidates,default=None)


def direct(G,a,b,overlap=True):
    """Find a leaf with nonzero conditional sign; all old and new choices,
    regardless of their order, reduce to the numbers of each kind of slot.
    No exterior-power or character test in this audit.
    """
    n=len(G[0])
    rows=[(v,sign(v)) for v in permutations(range(n))]
    for k in range(1,n+1):
        for l in range(k+1 if overlap else 1):
            r=k-l
            for t in range(min(1,n-k)+1):
                old=n-r-t
                if a*old+b*k>=a*(n-1):
                    continue
                # slots: both, only new, only old, none
                d=Counter()
                for v,sgn in rows:
                    left=v[:l]+v[k:n-t]
                    for g in G:
                        d[left,tuple(g[x] for x in v[:k])]+=sgn
                if any(d.values()):
                    return dict(first=k,shared=l,new_only=r,blank=t,
                                leaf=next((v,z,c) for (v,z),c in sorted(d.items()) if c))
    return None


def arithmetic():
    """Full field p=5. Prove the failure of parity by counting, and check
    the distinct midpoint task with exactly the same hidden transformation.
    """
    G=affine(5)
    A=survey(G)
    assert A["first_relation"]==3
    tri=list(permutations(range(5),3))
    events=Counter()
    for v in tri:
        mid=lambda x:(2*x[1]-x[0]-x[2])%5==0
        assert all(mid(v)==mid(tuple(g[x] for x in v)) for g in G)
        events[mid(v)]+=1
    assert events=={True:20,False:40}
    assert len({g[:2] for g in G})==len(G)
    cases=[]
    for a,b,shared in ((3,2,True),(2,1,False),(2,1,True),(4,3,True)):
        first=by_cost(A,a,b,shared)
        ref=direct(G,a,b,shared)
        assert (first[0] if first else None)==(ref["first"] if ref else None)
        cases.append(dict(old=a,new=b,allow_overlap=shared,prediction=first,observed=ref))
    assert [e["prediction"] for e in cases]==[None,None,(3,1,2),None]
    assert A["exterior"][0]["w"]==[0]*4
    return dict(data=A,checks=cases,midpoint_triples=events[True])


def run():
    g5=arithmetic()
    g7=survey(affine(7))
    assert g7["first_relation"]==3 and by_cost(g7,3,2,False)==(3,0,3)
    oddfree=tuple(v for v in permutations(range(5)) if sign(v)==1)
    alt=survey(oddfree)
    assert alt["first_relation"]==4 and by_cost(alt,3,2,False)==(4,0,4)
    # Negative control with a different group, where no information survives.
    sym=survey(tuple(permutations(range(5))))
    assert sym["first_relation"] is None and by_cost(sym,4,1) is None
    return dict(affine5=g5,affine7=g7,alternating5=alt,symmetric5=sym)


if __name__=="__main__":
    print(json.dumps(run(),indent=1,sort_keys=True))
