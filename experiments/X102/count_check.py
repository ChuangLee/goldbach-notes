#!/usr/bin/env python3
"""Integer and rational checks of COUNT; run clique_check.py first."""
import itertools,json,math
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

def divisors(q):
    out=[()]
    for p in q:out.extend([v+(p,) for v in out])
    return out

def split(q):
    for mask in range(1<<len(q)):
        yield tuple(a for i,a in enumerate(q) if (mask>>i)&1),tuple(a for i,a in enumerate(q) if not (mask>>i)&1)

def cycles(perm):
    unseen=set(perm); result=[]
    while unseen:
        j=min(unseen);c=[]
        while j in unseen:
            unseen.remove(j);c.append(j);j=perm[j]
        result.append(c)
    return result

def polys(rows,small,m):
    lhs=Counter();rhs=Counter()
    for n,w,qs in rows:
        single=tuple(sorted(q for q in qs if small(q)))
        residues=tuple(sorted(q%m for q in qs if not small(q)))
        lhs[single,residues]+=w
        if len(single)!=len(qs):continue
        for perm in itertools.permutations(range(len(single))):
            cy=cycles(perm)
            a=tuple(sorted(single[c[0]] for c in cy if len(c)==1))
            b=tuple(sorted(math.prod(single[i] for i in c)%m for c in cy if len(c)>1))
            rhs[a,b]+=w*(-1)**(len(single)-len(cy))
    assert lhs==rhs
    return len(lhs)

def verify(ex,index):
    r,m,X,L,width=[ex[k] for k in ('r','m','U','L','width')]
    rows=ex['rows']; M=m if index!=4 else 1
    assert width%M==0
    S=width//M; small=lambda n:n**(r-1)<X
    legal=lambda d:d**(r-1)<=X**(r-2)
    assert 10*L>9*X
    # Choose an integer B which dominates V^(r+1), c=9/10.
    B=2**(r+1)
    while B**r * 9**(r*(r+1)) * X**((r-2)*(r+1)) < (10*S)**(r*(r+1)):B+=1
    assert legal(B*S)
    assert all(min(qs)>B for n,w,qs in rows)
    assert all((math.prod(v)<=S or not legal(math.prod(v))) for n,w,qs in rows for v in divisors(qs))
    @lru_cache(None)
    def mu(v):return (-1)**len(v)
    @lru_cache(None)
    def inv(v):
        if not v:return 1
        return -sum(inv(b) for a,b in split(v) if a and small(math.prod(a)))
    @lru_cache(None)
    def V(v):
        return sum(mu(b) for a,b in split(v) if not small(math.prod(a)))
    @lru_cache(None)
    def power(v,j):
        if not j:return mu(v)
        return sum(V(a)*power(b,j-1) for a,b in split(v) if a)
    @lru_cache(None)
    def G(v):
        assert all(not power(v,j) for j in range(r-2,len(v)+1))
        f=sum(F(power(v,j),j+1) for j in range(r-2))
        return f-F(sum(mu(a)*inv(b) for a,b in split(v)),r)
    residual=[]; mass=sum(w for n,w,q in rows if len(q)==1)
    base=next(q for n,w,q in rows if len(q)==r)
    local=Counter(); repairs=Counter()
    for n,w,qs in rows:
        predicts=sum(G(v) for v in divisors(qs) if math.prod(v)<=S)
        delta=F(int(len(qs)==1))-predicts
        assert delta==-F(mu(tuple(qs)),r)
        residual.append(delta)
        for q in qs:
            if not small(q):local[n//q]+=1
        for sub in divisors(tuple(q for q in qs if small(q))):
            if len(sub)>=2:repairs[n//math.prod(sub)]+=math.factorial(len(sub)-1)
    assert local==repairs
    n0=math.prod(base)
    assert all(local[n0//math.prod(sub)]==math.factorial(len(sub)-1) for sub in divisors(base) if len(sub)>=2)
    terms=polys(rows,small,m)
    assert len(rows)==math.factorial(r)==r*mass
    assert sum(w*e for (n,w,q),e in zip(rows,residual))==mass
    assert all(abs(a*b)==F(1,r*r) for a,b in itertools.product(residual,repeat=2))
    return dict(r=r,M=M,S=S,B=B,number_rows=len(rows),terms=terms,
        prime_mass=mass,max_error=str(max(map(abs,residual))),max_tensor_error=str(max(map(abs,residual))**2),
        repairs=len(local),tensor_cells=len(rows)**2,tensor_delta_prime=mass**2)

def control(first):
    X=2*first['U'];S=2*first['width'];r=first['r']
    small=lambda n:n**(r-1)<X
    legal=lambda d:d**(r-1)<=X**(r-2)
    # Multiplying a real kernel by the prime 2 preserves all short zero moments here.
    w2=[[2*n,w,[2]+q] for n,w,q in first['rows']]
    moments=Counter()
    for n,w,q in w2:
        for sub in divisors(q):
            d=math.prod(sub)
            if legal(d):
                assert d<=S
                moments[d]+=w
    assert all(not v for v in moments.values())
    p=sum(w for n,w,q in w2 if len(q)==1)
    unfiltered=sum(w*(-1)**len(q) for n,w,q in w2)
    filtered=sum(w*(-1)**len(q) for n,w,q in w2 if 2 not in q)
    assert p==filtered==0 and unfiltered==6
    return dict(r=r,X=X,S=S,legal_nonempty_marks=len(moments),prime_mass=p,
                mobius_before_filter=unfiltered,mobius_after_filter=filtered)

if __name__=='__main__':
    ex=json.loads(Path(__file__).with_name('clique_check.json').read_text())['examples']
    print(json.dumps(dict(checks=[verify(v,i) for i,v in enumerate(ex)],control=control(ex[0])),indent=2))
