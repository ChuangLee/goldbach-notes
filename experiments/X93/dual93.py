"""Projection, exact dual witnesses and the effect of a second lifting rule."""
from high93 import admissible, choices, profiles, directions, expansion, raw, diff, potential
from math import prod
from itertools import product
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json

def plus(d,k,e):
    for a,v in e.items():
        d[a]=d.get(a,0)+k*v
        if d[a]==0:del d[a]
    return d

@lru_cache(None)
def new_den(s):
    return sum(6*(1+b*b) for t,w in directions(s) for A in combinations(t,3) for b in w
        if b>=4 and min(A)>=4 and admissible(t,w,A,b,'both'))
@lru_cache(None)
def reprice(shape):
    R=Counter()
    for i,(t,w) in enumerate(directions(shape)):
        for z,A,x in profiles(t,3):
            for r,(b,),y in profiles(w,1):
                if min(len(z),len(r))<3 or len(z)+len(r)<7: continue
                if not admissible(z,r,A,b,'both'):continue
                s=(r,z) if i else (z,r)
                R[s]+=x*y*(1+b*b)
    E={s:Q(v,new_den(s)) for s,v in R.items() if v}
    assert E.get(shape,0)==int(choices(shape)>0)
    return E

@lru_cache(None)
def profiles_new(t,slots,u):
    out=Counter()
    for marks in product(range(slots+1),repeat=len(t)):
        blocks=[[] for k in range(slots+1)]
        for m,h in zip(t,marks):blocks[h].append(m)
        A=tuple(sum(block) for block in blocks[1:])
        if min(A)<4:continue
        weight=prod((1-2*u)*diff(block)+u*diff(block,1,3) for block in blocks[1:])
        if weight:
            z=tuple(sorted(blocks[0]+list(A)))
            assert len(z)==len(t) or potential(z)<potential(t)
            out[(z,A)]+=weight
    return [(z,a,v) for (z,a),v in out.items() if v]

@lru_cache(None)
def alt(shape,u=Q(1,2)):
    R=Counter()
    for i,(t,w) in enumerate(directions(shape)):
        for z,A,x in profiles_new(t,3,u):
            for r,(b,),y in profiles_new(w,1,u):
                if min(len(z),len(r))<3 or len(z)+len(r)<7: continue
                if not admissible(z,r,A,b,'both'):continue
                s=(r,z) if i else (z,r)
                R[s]+=x*y
    E={s:Q(v,choices(s)) for s,v in R.items() if v}
    assert E.get(shape,0)==int(choices(shape)>0)
    return E

knots=tuple(Q(i,4) for i in range(5))

def closure(seed,parameters=knots):
    out=set(seed);todo=list(seed)
    while todo:
        z=todo.pop()
        for s in set(expansion(z))|set(reprice(z))|set().union(*(set(alt(z,u)) for u in parameters)):
            if s not in out:out.add(s);todo.append(s)
    return sorted(out,key=lambda z:(sum(map(len,z)),z))

def develop(z,E):
    @lru_cache(None)
    def inverse(row):
        ans={row:Q(1)}
        for x,v in E(row).items():
            if x!=row:plus(ans,-v,inverse(x))
        return ans
    return {s:{} if choices(s) else inverse(s) for s in z}

def push(row,E):
    out={}
    for s,c in row.items():plus(out,c,E(s))
    return out
def kernel(Z,E):
    pivots={}
    invisible=[]
    for z in Z:
        row=E(z)
        d={z:Q(1)}
        while row:
            pivot=min(row);q=row[pivot]
            if pivot not in pivots:
                pivots[pivot]=(plus({},Q(1)/q,row),plus({},Q(1)/q,d))
                break
            r,t=pivots[pivot]
            row=plus(row,-q,r);plus(d,-q,t)
        if not row:
            assert not push(d,E)
            invisible.append(d)
    return invisible
def norm(row):return sum(map(abs,row.values()))
if __name__=='__main__':
    seeds=[((4,4,5,5),(4,4,5,5)),((1,1,2,2,4,8),(1,1,2,5,9)),((2,2,3,4,7),(1,2,3,4,8)),
           ((3,4,5,6),(2,2,2,3,9)),((4,5,9),(1,2,2,4,9)),((1,1,4,5,7),(1,1,2,2,2,10))]
    Z=closure(seeds)
    W=[s for s in Z if not choices(s)]
    R=develop(Z,expansion)
    T=develop(Z,reprice)
    S=develop(Z,alt)
    for E,F in ((expansion,R),(reprice,T),(alt,S)):
        for z in Z:
            assert push(F[z],lambda x:F[x])==F[z]
            assert not push(F[z],E)
            assert {x:v for x,v in F[z].items() if not choices(x)}==({} if choices(z) else {z:1})
        assert len(kernel(Z,lambda z:E(z).copy()))==len(W)
    A={s:push(R[s],alt) for s in W}
    J={s:push(R[s],reprice) for s in W}
    assert R==T and not any(J.values())
    inv=kernel(W,lambda z:A[z].copy())
    for d in inv:
        lam=push(d,lambda z:R[z])
        assert not push(lam,expansion) and not push(lam,alt)
    def both(z):
        return {(k,t):v for k,E in enumerate((expansion,alt)) for t,v in E(z).items()}
    assert len(kernel(Z,both))==len(inv)
    w=max(W,key=lambda x:norm(A[x]))
    assert A[w]
    m=max(A[w],key=lambda v:abs(A[w][v]))
    blank,=inv
    assert blank=={seeds[0]:1}
    blind=[s for s in W if s!=seeds[0]]
    obs=[max(A[s],key=lambda v:abs(A[s][v])) for s in blind]
    factors=[2*A[s][c] for s,c in zip(blind,obs)]
    for u in knots:
        for s in W:
            row=push(R[s],lambda x:alt(x,u))
            assert [row.get(c,0) for c in obs]==[a*u*(s==w0) for w0,a in zip(blind,factors)]
    witness=plus(R[w].copy(),-sum(R[w].values()),blank)
    assert not sum(witness.values())
    den=norm(witness)/2
    pos={s:v/den for s,v in witness.items() if v>0}
    neg={s:-v/den for s,v in witness.items() if v<0}
    assert sum(pos.values())==sum(neg.values())==1
    assert push(pos,expansion)==push(neg,expansion) and push(pos,reprice)==push(neg,reprice)
    gap=push(pos,alt).get(m,0)-push(neg,alt).get(m,0)
    assert gap==A[w][m]/den
    def summ(z):return dict(shape=z,base=int(raw(z)),projected=str(sum(v*raw(k) for k,v in R[z].items())),
        alternate_projected=str(sum(v*raw(k) for k,v in S[z].items())),
        base_TV=str(norm(R[z])),alternate_TV=str(norm(S[z])))
    print(json.dumps(dict(states=len(Z),states_two_values=len(closure(seeds,[Q(1,2)])),
        polynomial_diagonal=[dict(source=s,column=c,coefficient=str(a)) for s,c,a in zip(blind,obs,factors)],
        probabilities=dict(blank=seeds[0],normalizer=str(den),observed_gap=str(gap),
            target_gap=str(sum(raw(s)*v for s,v in witness.items())/den),
            positive=[dict(shape=k,mass=str(v)) for k,v in sorted(pos.items())],
            negative=[dict(shape=k,mass=str(v)) for k,v in sorted(neg.items())]),original_blind_dim=len(W),repriced_changes=sum(expansion(s)!=reprice(s) for s in Z),projection_repriced_changes=sum(R[s]!=T[s] for s in Z),second_blind_dim=len(W),combined_blind_dim=len(inv),
        max_TV=str(max(map(norm,R.values()))),max_alt_TV=str(max(map(norm,S.values()))),
        witness=dict(source=w,column=m,old='0',second=str(A[w][m]),
            extension=[dict(shape=k,mass=str(v)) for k,v in sorted(R[w].items())]),
        examples=list(map(summ,seeds))),indent=2))
