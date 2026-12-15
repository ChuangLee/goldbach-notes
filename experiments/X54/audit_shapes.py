"""Independent exact rational checks of PARITY packets and the forbidden-band parity identity."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from collections import Counter
import json

def subsets(a):
    for k in range(len(a)+1):
        yield from combinations(range(len(a)),k)

def affine_packet(q,t):
    stars=[]
    for ix,x in enumerate(q):
        v=(1-x)/3
        stars.append(([x,v-F(2,1000),v,v+F(2,1000)],(ix,)))
    for i,j in combinations(range(5),2):
        v=(1-q[i]-q[j])/2
        stars.append(([q[i],q[j],v-F(1,1000),v+F(1,1000)],(i,j)))
    answers=set()
    min_gap=1
    def check(values,r):
        assert sum(values)==1
        nums={d:sum(values[i] for i in d) for d in subsets(values)}
        vis=[d for d,y in nums.items() if y<F(1,2)]
        nonlocal min_gap
        min_gap=min(min_gap,min(abs(y-F(1,2)) for y in nums.values()))
        assert all(len(d)<=2 for d in vis)
        answers.update(nums[d] for d in vis if d)
        b={d:sum((-1)**(len(e)-len(d)) for e in vis if set(d)<=set(e)) for d in vis}
        assert b[()]==r
        return b
    qcol=check(q,6)
    tcol=check(t,-2)
    assert all(qcol[(j,)]==-3 for j in range(5))
    assert all(qcol[d]==1 for d in combinations(range(5),2))
    assert all(tcol[(j,)]==1 for j in range(3))
    for values,target in stars:
        col=check(values,0)
        assert col[(0,)]==-2
        assert all((-1)**len(k)*v>=0 for k,v in col.items())
        assert set(k for k in col if len(k)==2)=={(0,1),(0,2),(0,3)}
        assert (col[(0,)] if len(target)==1 else col[(0,1)])!=0
    return answers,min_gap

def cover(X,U):
    # count all divisors directly, including squarefull and even inputs
    total=Counter()
    actual=[[] for _ in range(X+1)]
    for d in range(1,X+1):
        for x in range(d,X+1,d):
            actual[x].append(d)
    for Y in range((X+U-1)//U,isqrt(X)+1):
        for x in range(X//2+1,X+1):
            ds=actual[x]
            if any(Y<2*d<=2*Y for d in ds):continue
            k=sum(2 if d<=Y else 1 if Y*d<=X else 0 for d in ds)
            assert k==len(ds) and all(d<=U for d in ds if Y*d<=X)
            total['central_identity']+=1
    for x in range(X//2+1,X+1):
        ds=actual[x]
        if not any(X<2*d*d and d*d<=X for d in ds):
            assert 2*sum(d*d<=X for d in ds)==len(ds)
            total['root_identity']+=1
        if not any(X<=2*U*d and d<=U for d in ds):
            assert 2*sum(d<=U for d in ds)==len(ds)
            total['no_boundary']+=1
            if not any(d>1 and x%(d*d)==0 for d in ds):
                assert (2*sum(d<=U for d in ds)-(-1)**(len(ds).bit_length()-1))%3==0
                total['squarefree_mod_3']+=1
    return dict(X=X,U=U,**total)

if __name__=='__main__':
    p=[]
    for q,t in [([18000,19000,20000,21000,22000],[30000,33000,37000]),
                ([17993,18995,20001,21003,22008],[29997,33001,37002])]:
        p.append(affine_packet([F(x,100000) for x in q],[F(x,100000) for x in t]))
    gap=min(abs(x-y) for x in p[0][0] for y in p[1][0])
    print(json.dumps(dict(packets=[dict(visible_exponents=len(s),min_half_gap=str(g)) for s,g in p],
                          separation=str(gap),identities=[cover(X,U) for X,U in ((1600,53),(3998,88),(6400,120))]),indent=2))
