"""Compile vanished marginals into a pair of experiments with a feedback advantage.
All costs are exact. "terminal" is exact with one terminal query. "free" only
claims attainability if the unrestricted upper bound has a certificate.
"""
from fractions import Fraction as Q
from math import comb, prod
from itertools import combinations, product
from pathlib import Path
import json
import sys


def mass(v):
    return sum(comb(len(v)-1,j)*abs(x) for j,x in enumerate(v))


def optimal(t,s):
    # After parity is factored out, P(0)=1, deg P<=s. Pick a vertex.
    if not 0<=s<=t:
        raise ValueError("require k>=d>=1")
    if s==1:
        r=t//2+1
        return tuple(Q(r-j,r) for j in range(t+1)), (r,)
    if s==0:
        return (Q(1),)*(t+1), ()
    if s==t:
        return (Q(1),)+(Q(0),)*t, tuple(range(1,t+1))
    def candidates():
        for zeros in combinations(range(1,t+1),s):
            p=tuple(Q(prod(k-j for k in zeros),prod(zeros)) for j in range(t+1))
            yield mass(p), zeros, p
    _, roots, p=min(candidates())
    return p, roots


def compile_law(d,k,m):
    assert m>=2 and k>=d>=1
    t,s=k-1,k-d
    p,roots=optimal(t,s)
    C=mass(p)
    radii=[(-1)**j*q for j,q in enumerate(p)]
    # Summing out one coordinate of h amounts to h(j)+h(j+1).
    erasures=[]
    h=radii
    for ell in range(1,t+1):
        h=[a+b for a,b in zip(h,h[1:])]
        if ell<=s:
            erasures.append((ell+1)*mass(h)/C)
        else:
            assert not any(h)
    assert not s or erasures[-1]>0
    ok=all(x<=1 for x in erasures)
    gain=Q(m**t)/C
    # In the one-terminal-query model y_v is a sign with this conditional
    # mean times the hidden sign. The targets for all v compile by Hamming distance.
    means=[val/(m-1)**i for i,val in enumerate(radii)]
    assert max(map(abs,means))==1
    if s==0: assert C==2**t
    if s==1: assert C==comb(t,t//2)
    cert="path table" if s<=1 else "signed mixture" if ok else None
    return dict(d=d,k=k,m=m,roots=roots,C=str(C),terminal_means=list(map(str,means)),
                terminal_gain=str(gain),free_upper=str(gain),
                free_exact=str(gain) if cert else None,free_certificate=cert,
                fixed_omission_bounds=list(map(str,erasures)))


def signed_pair(d,k,m):
    """Small explicit signed mixture. Negative terms are cancelled before export."""
    t=k-1
    if m**t>10:
        raise ValueError("explicit expansion is limited to ten output addresses")
    rule=compile_law(d,k,m)
    means=list(map(Q,rule["terminal_means"]))
    words=list(product(range(m),repeat=t))
    coeff=[]
    for x in words:
        w=[means[sum(a!=b for a,b in zip(x,v))] for v in words]
        for y in product((-1,1),repeat=len(w)):
            value=sum(a*b for a,b in zip(y,w))
            if value:
                coeff.append((x+y,value))
    from math import lcm
    den=lcm(*(v.denominator for _,v in coeff))
    bags=[[],[]]
    for row,w in coeff:
        bags[int(w<0)].extend([row]*int(abs(w)*den))
    assert len(bags[0])==len(bags[1])
    return dict(p=bags[0],q=bags[1],budget=k)


def audit(d,m):
    """Average over answers to every relevant fixed tree selection, k=d+1.
    Reduce under leaf transitivity and ignore internal queries outside both paths.
    No use of the total variation formula or the count of shared prefixes.
    """
    r=d//2+1
    def conditional(v,look):
        # Common denominator (mr)(m-1)^d. For each possible erased layer
        # compute a product of conditional means from the raw sign rule.
        terms=[0 if v[:i] not in look else
               m-1 if look[v[:i]]==c else -1 for i,c in enumerate(v)]
        return (m*r-d)*prod(terms)+(m-1)*sum(prod(terms[:i]+terms[i+1:]) for i in range(d))
    def test(v,w,vis):
        tot=0
        for answers in product(range(m),repeat=len(vis)):
            obs=dict(zip(vis,answers))
            tot+=max(abs(conditional(v,obs)),abs(conditional(w,obs)))
        return Q(tot,m**len(vis)*m*r*(m-1)**d)
    v=(0,)*d
    prefix=[v[:i] for i in range(d)]
    one=test(v,v,prefix)
    # Two leaves differ first at i. Local independent letter permutations
    # allow both tails to be labelled 0 afterwards.
    two=Q(0)
    for i in range(d):
        w=v[:i]+(1,)+v[i+1:]
        avail=sorted(set(prefix)|{w[:j] for j in range(d)})
        for vis in combinations(avail,d-1):
            two=max(two,test(v,w,vis))
    assert max(one,two)==Q(comb(d,d//2),m**d)
    return dict(d=d,m=m,one=str(one),two=str(two))


def record():
    return dict(boundary=[compile_law(*a) for a in [(3,3,2),(3,3,3),(3,4,2),
                  (3,4,5),(5,6,17),(12,13,2),(100,101,2)]],
                beyond=[compile_law(t+1-s,t+1,2) for s in [2,3] for t in [4,7,12,18,30]],
                tree=[audit(*v) for v in [(1,3),(2,3),(3,2),(3,5),(3,8),(4,3),(5,3)]])


if __name__=="__main__":
    args=sys.argv[1:]
    if len(args)==3:
        print(json.dumps(compile_law(*map(int,args)),ensure_ascii=False))
    elif len(args)==4 and args[0]=="--pair":
        print(json.dumps(signed_pair(*map(int,args[1:]))))
    else:
        assert args in ([],["--write"])
        out=json.dumps(record(),ensure_ascii=False,indent=2)+"\n"
        path=Path(__file__).with_suffix(".json")
        if args:
            path.write_text(out)
        else:
            assert path.read_text()==out
        for row in json.loads(out)["beyond"]:
            print(row["d"],row["k"],row["C"],row["free_exact"])
