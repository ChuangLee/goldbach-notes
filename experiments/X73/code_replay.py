"""Exact finite checks for CSP-LOWER.md, standard Python 3.9+ only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from random import Random
from math import log2
import json

def parity(v):
    return bin(v).count('1')&1

def choose_code(L,r,count,seed):
    rng=Random(seed)
    pairs=list(combinations(range(L),2))
    D=count*len(pairs)
    for trial in range(2000):
        rows=[]
        for i,j in pairs:
            labels=rng.sample([(u,v) for u in range(1,2**r) for v in range(1,2**r)],count)
            rows.extend((i,j,u,v,(u<<(i*r))^(v<<(j*r))) for u,v in labels)
        forms=[x[-1] for x in rows]
        word=lambda u: sum(parity(u&mask)<<j for j,mask in enumerate(forms))
        code=set(map(word,range(1<<(L*r))))
        if len(code)<(1<<(L*r)): continue
        witnesses=[]
        for k in range(1,7):
            for S in combinations(range(D),k):
                acc=0
                for j in S: acc^=forms[j]
                if acc==0:
                    witnesses.append(S)
                    break
            if witnesses:break
        if witnesses and len(witnesses[0])>=4:
            return rows,sorted(code),witnesses[0],trial
    raise ArithmeticError("no code")
def channel(code,D,S,theta):
    positions=sorted(set(S))
    prior=Counter(tuple((word>>j)&1 for j in positions) for word in code)
    full=Counter({w:1 for w in product(range(2),repeat=len(positions))})
    def law(distribution):
        accum={}
        for z in product(range(2),repeat=len(S)):
            v=F(0)
            for word,weight in distribution.items():
                q=F(weight,sum(distribution.values()))
                for j,a in zip(S,z):
                    q*= (1+theta*(-1)**(a+word[positions.index(j)]))/2
                v+=q
            accum[z]=v
        assert sum(accum.values())==1
        return accum
    real,ref=law(prior),law(full)
    tv=sum(abs(real[z]-ref[z]) for z in ref)/2
    chi=sum((real[z]-ref[z])**2/ref[z] for z in ref)
    rhs=F(0)
    for t in range(1,len(positions)+1):
        for idx in combinations(positions,t):
            if all(sum((w>>j)&1 for j in idx)%2==0 for w in code):
                term=F(1)
                for j in idx:
                    a=S.count(j)
                    e=0
                    for bits in product((0,1),repeat=a):
                        w1=F(1)
                        w0=F(1)
                        for b in bits:
                            w1*=(1-theta*(-1)**b)/2
                            w0*=(1+theta*(-1)**b)/2
                        e+=(w0-w1)**2/(2*(w0+w1))
                    assert e<=2*theta**2*a
                    term*=e
                rhs+=term
    assert chi==rhs and (0<=tv<=1)
    return {"indices":S,"TV":str(tv),"chi2":str(chi)}
def check(L,r,count,seed,trial_mode=False):
    rows,code,dual,trial=choose_code(L,r,count,seed)
    D=len(rows)
    dmin=len(dual)
    for t in range(1,dmin):
        for S in combinations(range(D),t):
            # Representation independent of the direct syndrome computation.
            hist=Counter(sum(((u>>j)&1)<<c for c,j in enumerate(S)) for u in code)
            assert len(hist)==2**t and max(hist.values())==min(hist.values())
    theta=F(1,2)
    channels=[channel(code,D,S,theta) for S in (dual[:-1],dual,dual+(dual[0],))]
    assert F(channels[0]["TV"])==0
    assert F(channels[1]["chi2"])==theta**(2*dmin)
    # Every ideal column function is a vector of Walsh monomials. A monomial is
    # encoded by its subset mask. Exact averaging over all column assignments
    # is the test for the zero mask.
    rng=Random(seed+1)
    tries=10
    summaries=[]
    for rep in range(tries):
        true=[rng.randrange(1<<r) for _ in range(L)]
        bits=[parity(u&true[i])^parity(v&true[j]) for i,j,u,v,_ in rows]
        target=sum(a<<i for i,a in enumerate(bits))
        assert target in code
        atom=lambda i,u:1<<((i<<r)+u)
        labels=[atom(i,u) for i,u in enumerate(true)]
        reward=F(0)
        for (i,j,a,b,_),sgn in zip(rows,bits):
            best=[F(0),F(0)]
            for u,v in product(range(1<<r),repeat=2):
                z=parity(a&u)^parity(b&v)
                score=F(1+(labels[i]^labels[j]^atom(i,u)^atom(j,v)==0),2)
                best[z]=max(best[z],score)
            assert best[sgn]==1 and best[1-sgn]==F(1,2)
            reward+=((1+theta)*best[sgn]+(1-theta)*best[1-sgn])/2
        assert reward/D==F(3,4)+theta/4
        # A perturbation of one physical output component still satisfies
        # uniqueness on each good edge, and the triangle consistency rule.
        labels[rep%L]^=atom((rep+1)%L,0)
        good={}
        for i,j in combinations(range(L),2):
            winners=[(u,v) for u,v in product(range(1<<r),repeat=2)
                     if labels[i]^labels[j]^atom(i,u)^atom(j,v)==0]
            assert len(winners)<=1
            if winners: good[i,j]=winners[0]
        for i,j,l in combinations(range(L),3):
            if all(x in good for x in ((i,j),(i,l),(j,l))):
                x,y=good[i,j]
                y2,z=good[j,l]
                assert y==y2 and good[i,l]==(x,z)
        summaries.append(len(good))
    # Uniformly random sign target; compute actual nearest-word distances.
    samples=[rng.randrange(1<<D) for _ in range(256)]
    far=[min(bin(n^v).count('1') for v in code) for n in samples]
    # Remove orthogonality: all column symbols are +1. Every check has both
    # signs available to the row and the all-positive column now wins both.
    for i,j,a,b,_ in rows:
        assert {parity(a&u)^parity(b&v) for u,v in product(range(1<<r),repeat=2)}=={0,1}
    return {"L":L,"r":r,"checks":D,"repetitions_per_edge":count,"seed":seed,
            "selected_trial":trial,"forms":[x[-1] for x in rows],"dual_distance":dmin,
            "dual_witness":dual,"channel":channels,"code_size":len(code),
            "planted_value_theta_half":"7/8","perturbed_good_edges":summaries[0],
            "distance_histogram":dict(sorted(Counter(far).items())),
            "removed_orthogonality_all_signs_satisfied":True}
def h(p):
    return -p*log2(p)-(1-p)*log2(1-p)
assert h(1/1024)<1/64 and h(.1)<.47
print(json.dumps({"original":check(4,2,2,8392),
    "transfer":check(5,2,2,45905,True),
    "asymptotic_binary_entropies":[round(h(1/1024),8),round(h(.1),8)]},indent=2,sort_keys=True))
