#!/usr/bin/env python3
"""Finite exact checks. The finite deleted prime bands are toy scales, not asymptotic ones."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, lcm, sqrt
import json


def prime(x):
    return x>=2 and all(x%j for j in range(2,isqrt(x)+1))


def build(N, high, low=3):
    strip=[p for p in range(low,high+1) if prime(p) and N%p]
    def residual(v):
        for p in strip:
            while v%p==0:v//=p
        return v
    obs=[(residual(x),residual(N-x)) for x in range(1,N)]
    labels=sorted({x for x,y in obs})
    P=Counter(obs)
    mu=Counter(x for x,y in obs)
    groups=defaultdict(Counter)
    group_pairs=Counter()
    for x,y in obs:
        groups[gcd(x,N)][x]+=1
        group_pairs[gcd(x,N),gcd(y,N)]+=1
    Q=defaultdict(F)
    for (a,b),mass in group_pairs.items():
        for x,cx in groups[a].items():
            for y,cy in groups[b].items():
                Q[x,y]+=F(mass*cx*cy, groups[a].total()*groups[b].total())
    for x in labels:
        assert sum(Q[x,y] for y in labels)==mu[x]
        assert sum(Q[y,x] for y in labels)==mu[x]
    A=[[F(P[x,y]-Q[x,y],N-1) for y in labels] for x in labels]
    scale=lcm(*(t.denominator for row in A for t in row))
    A=[[int(t*scale) for t in row] for row in A]
    assert all(sum(row)==0 for row in A) and A==list(map(list,zip(*A)))
    return labels,strip,A,scale,[F(mu[x],N-1) for x in labels],obs


def sampler(labels,p,level,degree):
    counts=Counter()
    if degree is None:
        for S in range(1<<len(labels)):
            counts[S]=level**S.bit_count()*(p-level)**(len(labels)-S.bit_count())
    else:
        for coeff in product(range(p),repeat=degree+1):
            mask=0
            for i,x in enumerate(labels):
                y=0
                for a in coeff:y=(y*x+a)%p
                mask|=int(y<level)<<i
            counts[mask]+=1
    for i in range(len(labels)):
        assert sum(c for mask,c in counts.items() if mask>>i&1)*p==level*counts.total()
    return counts


def exact(A,scale,counts,alpha):
    n=len(A)
    allbits=(1<<n)-1
    involved={mask:tuple(i for i in range(n) if mask>>i&1) for mask in counts}
    numer=0
    mass=0
    pair={}
    for post,C in enumerate(sorted(counts)):
        cols=involved[C]
        cand=[]
        for sign in product((-1,1),repeat=max(0,len(cols)-1)):
            weights=tuple(zip(cols,(1,)+sign))
            cand.append(tuple(abs(sum(a[j]*s for j,s in weights)) for a in A))
        for R in sorted(counts):
            if R>C:break
            val=max(sum(z[i] for i in involved[R]) for z in cand)
            prob=counts[C]*counts[R]*(2 if C!=R else 1)
            numer+=val*prob
            mass+=prob
            if R==C==allbits:pair["original"]=F(val,scale)
    assert mass==counts.total()**2
    pair["sampled"]=F(numer,scale*mass)/alpha**2
    assert pair["sampled"]>=pair["original"]
    return pair


def test(N,high,p=7,threshold=3,low=3):
    labels,strip,A,scale,mu,obs=build(N,high,low)
    n=len(A)
    alpha=F(threshold,p)
    res={}
    for name,deg in (('independent',None),('constant',0),('linear',1),('cubic',3),('all_colors',len(set(x%p for x in labels))-1)):
        freq=sampler(labels,p,threshold,deg)
        vals=exact(A,scale,freq,alpha)
        vals["distinct_masks"]=len(freq)
        vals["seed_count_one_side"]=freq.total()
        if deg is None:
            rows=sum(c*sqrt(sum(a[j]**2 for j in range(n) if M>>j&1))
                     for M,c in freq.items() for a in A)/freq.total()/scale/float(alpha)
            J=2*rows
            assert vals["sampled"]<=float(vals["original"])+2*J+1e-10
            assert float(vals["sampled"])>=J/(2*sqrt(3))-1e-10
            vals["J"]=J
        res[name]=vals
    mask=sum(int(prime(x))<<i for i,x in enumerate(labels))
    a=sum(mu[i] for i in range(n) if mask>>i&1)
    val=exact(A,scale,Counter({mask:1,(1<<n)-1:0}),a)["sampled"]
    # Weighted covariance moment: center the sampled-column mask, then expand
    # a five-color contribution on which a cubic hash can differ.
    colors=sorted(set(x%p for x in labels))
    signed={}
    for deg in [0,1,3,len(colors)-1]:
        freq=sampler(colors,p,threshold,deg)
        moment=F(0)
        for M,c in freq.items():
            term=1
            for j in range(min(len(colors),5)):
                term*=int(M>>j&1)*p-threshold
            moment+=c*term
        signed[str(deg)]=moment/freq.total()/threshold**min(len(colors),5)
    assert signed[str(len(colors)-1)]==0
    return dict(N=N,band=strip,labels=labels,alpha=alpha,prime_alpha=a,prime_cut=val,
                true_edges=obs,table_denominator=scale,table=A,sampling=res,
                common_modulus=p,distinct_colors=colors,centered_five_color_product=signed)


def adversary():
    def fourth(dependent):
        seq=list(product((-1,1),repeat=3 if dependent else 4))
        if dependent:
            seq=[x+(x[0]*x[1]*x[2],) for x in seq]
        for i in range(4):
            hist=Counter(x[:i]+x[i+1:] for x in seq)
            assert len(hist)==8 and max(hist.values())==min(hist.values())
        return F(sum(sum(x)**4 for x in seq),len(seq)*4**4)
    left,right=fourth(False),fourth(True)
    assert (left,right)==(F(5,32),F(1,4))
    return {"fully_independent_fourth":left,"three_wise_fourth":right}


def primitive_low_degree(N,high):
    def r(x):
        for p in range(3,high+1):
            if prime(p) and N%p:
                while x%p==0:x//=p
        return x
    graph=[(r(i),r(N-i)) for i in range(1,N)]
    labels=Counter(x for x,y in graph)
    a=F(sum(c for x,c in labels.items() if prime(x)),N-1)
    leaves=[(x,y) for x,y in graph if 2*x>N and 3*y>N and prime(x)]
    # 2 was not deleted. Both endpoints therefore have a single preimage.
    assert all(labels[x]==labels[y]==1 for x,y in leaves)
    Y={y for x,y in leaves}
    d=Counter(gcd(x,N) for x,y in graph)
    attached=Counter(gcd(x,N) for x,y in graph if y in Y)
    hits=Counter(x for x,y in graph if y in Y)
    test=F(0)
    for x,c in labels.items():
        diff=abs(hits[x]-F(c*attached[gcd(x,N)],d[gcd(x,N)]))
        test+=(F(int(prime(x)),a)-1)*diff/(N-1)
    mass=F(len(Y),N-1)
    assert mass>0 and test>0
    return dict(N=N,band_upper=high,prime_mass=a,leaf_count=len(Y),sample_pairs=leaves[:6],
                leaf_mass=mass,unnormalized_gain=test,epsilon_lower_squared=test**2/mass)


if __name__=="__main__":
    result={"original":test(22,13),"unseen":test(26,13),"changed_band":test(14,13,low=5),
            "second_unseen":test(18,19,p=5,threshold=2,low=5),"remove_one_moment":adversary(),
            "real_low_degree":[primitive_low_degree(N,43) for N in (1000,2026,4096)]}
    print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2,default=str))
