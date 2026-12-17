"""Two arbitrarily separated windows, every residue histogram, and a fixed real partner."""
from collections import Counter
from itertools import product,combinations
from math import prod
from pathlib import Path
from origin import primes, locate
import json

HERE=Path(__file__).resolve().parent
cfg=json.loads((HERE/"windows-plan.json").read_text())


def tiles(u,R):
    M=2*R+sum(u)
    V=[[0,M],[0,M]]
    for b in product((0,1),repeat=len(u)):
        V[sum(b)%2].append(R+sum(x*z for x,z in zip(u,b)))
    X,Y=map(sorted,V)
    assert [M-x for x in reversed(X)]==Y
    assert len(set(X+Y))==2+2**len(u)
    return X,Y


def tri(S,h,t):
    return sum(a+h in S and a+t in S for a in S)


def dist(S):
    return Counter(x-y for x in S for y in S)


def hist(B,q):
    return Counter(a%q for a in B)


def factors(u,V):
    X,Y=V
    assert dist(X)==dist(Y)
    # For every q on the list, toggling one invisible coordinate exchanges
    # the two interiors. The two endpoints are common.
    blind={}
    for q in list(range(2,cfg['qmax']+1))+[cfg['guard']]+[a*b for a,b in combinations(cfg['join'],2)]:
        i=next((i for i,d in enumerate(u) if d%q==0),None)
        if i is None:
            assert q>cfg["qmax"] and hist(X,q)!=hist(Y,q)
            continue
        assert hist(X,q)==hist(Y,q)
        blind[q]=i
    assert hist(X,prod(cfg['join']))!=hist(Y,prod(cfg['join']))
    return blind


def example(n,mult=(1,1,1)):
    p=primes(n)
    u=[a*b for a,b in zip(cfg['weights'],mult)]
    X,Y=tiles(u,cfg['edge'])
    U=sorted(set(X+Y))
    step=min(y-x for x,y in zip(U,U[1:]))
    qs=[q for q in range(2,cfg["qmax"]+1) if p[q]]
    interval=range(n//2+1,n//2+1+step//2)
    assert 3*(interval[-1]+U[-1])<2*n
    allowed=[a for a in interval if all((a+d)%q for d in U for q in qs)]
    A=[a for a in allowed if not any(p[n-a-x] for x in X)]
    if not A:
        return dict(N=n,failed="no cold copy",rough=len(allowed))
    V=[sorted(a+x for a in A for x in K) for K in (X,Y)]
    m=len(A)*len(X)
    assert all(len(set(B))==m for B in V)
    assert V[0][0]==V[1][0] and V[0][-1]==V[1][-1]
    assert dist(V[0])==dist(V[1])
    equality=factors(u,[X,Y])
    for q in equality:
        assert hist(V[0],q)==hist(V[1],q)
    pairs={a*b:sum((hist(V[0],a*b)-hist(V[1],a*b)).values()) for a,b in combinations(cfg["join"],2)}
    combined=prod(cfg["join"])
    joint=hist(V[0],combined)-hist(V[1],combined)
    t=[tri(set(B),cfg['edge'],U[-1]) for B in V]
    assert t==[len(A),0]
    pair=[sum(p[n-x] for x in B) for B in V]
    assert pair[0]==0
    width=step-(A[-1]-A[0])
    # An integer window of width consecutive sites has diameter width-1.
    # Every nonempty occurrence therefore comes from just one translated A.
    assert width>0 and min(y-x for x,y in zip(U,U[1:]))>A[-1]-A[0]+width-1
    audit=[locate(B,n,qs,p) for B in V]
    assert [a["audit"][0][-1] for a in audit]==pair
    balanced=[q for q in qs if len(hist(V[0],q))==q-1]
    P=[x for x in range(V[0][0],V[0][-1]+1) if p[x]]
    real=locate(P,n,qs,p)
    def price(B,q):
        return round((q-1)**2*sum(k*k for k in hist(B,q).values())/len(B)**2-(q-1),6)
    comparison=[[q,price(V[0],q),price(P,q)] for q in qs]
    return dict(N=n,rough=len(allowed),base=A,one_table=m,templates=[X,Y],span=[V[0][0],V[0][-1]],
                width=width,common_templates_delta=sorted(dist(X).items()),counts=pair,
                pair_mod=pairs,triple=t,invisible_coordinates=equality,combined_mod=combined,
                changed=sum(joint.values()),only_zero_gaps=balanced,complete=balanced==qs,
                original=audit,real=real,collision=comparison)


def tiny():
    X,Y=tiles([4,8,16],4)
    A=[0,1]
    n=96
    B=[set(a+x for x in K for a in A) for K in (X,Y)]
    out=[]
    for w in (3,4,5):
        views=[[sum((1<<k) for k in range(w) if (t+k)%n in S)
                for t in range(n)] for S in B]
        diff=[]
        for d in range(n):
            def read(v):return Counter(zip(v,v[d:]+v[:d]))
            if read(views[0])!=read(views[1]):
                diff.append(d)
        out.append([w,len(diff),diff[:3]])
    assert out[0][1]==0 and out[-1][1]
    # Two independently reversible placements. Test every pair of signs and every hot/cold rule.
    K=[set(x+64*y for x in v for y in w) for v,w in product((X,Y),repeat=2)]
    assert all(dist(z)==dist(K[0]) for z in K)
    tags=[[tri(z,4,36),tri(z,256,2304)] for z in K]
    assert len(set(map(tuple,tags)))==4
    private=[min(z-set().union(*(t for t in K if t is not z))) for z in K]
    for word in product((0,1),repeat=4):
        marked={v for v,b in zip(private,word) if b}
        assert [len(z&marked) for z in K]==list(word)
    return dict(period=n,window_width_and_different_lags=out,
                two_coordinates=tags,private=private,patterns=16)


def run():
    new=json.loads((HERE/'rewire-plan.json').read_text())
    return dict(toy=tiny(),tables=[example(n) for n in cfg['centers']],
                repaired=[example(n,new['multiplier']) for n in new['fresh']])


if __name__=='__main__':
    print(json.dumps(run(),separators=(",",":")))
