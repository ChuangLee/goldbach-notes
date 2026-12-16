"""Exact parity witnesses for proper coarsenings, plus sharp target differences."""
from itertools import permutations,combinations,product
from collections import Counter
from math import prod,factorial
from fractions import Fraction as Q
import json
def delta(t):return prod(y-x for x,y in combinations(t,2))
def parts(n):
    if not n:yield ();return
    for z in parts(n-1):
        for j in range(len(z)):yield z[:j]+(z[j]+(n-1,),)+z[j+1:]
        yield z+((n-1,),)
def collapse(z,t):return tuple(sum(t[i] for i in p) for p in z)
def rows(b,r):
    assert sum(r)==0 and tuple(sorted(r))==r and delta(r)>0
    w={}
    for u in permutations(r):
        t=tuple(x+y for x,y in zip(b,u))
        assert min(t)>0 and all(x<y for x,y in zip(t,t[1:]))
        w[t]=1 if delta(u)>0 else -1
    assert len(w)==factorial(len(b)) and sum(w.values())==0
    return w
def run(b,c,r,s):
    n=sum(b);assert n==sum(c)
    A,B=rows(b,r),rows(c,s)
    k,l=len(b),len(c)
    size=len(A)*len(B)
    cnt=0
    for p,q in product(parts(k),parts(l)):
        obs=Counter()
        for x,a in A.items():
            for y,d in B.items():obs[collapse(p,x),collapse(q,y)]+=a*d
        if len(p)==k and len(q)==l:assert sum(abs(v) for v in obs.values())==size
        else:
            assert not any(obs.values())
            cnt+=1
    def gap(f):return Q(2,size)*sum(a*d*f(x,y) for x,a in A.items() for y,d in B.items())
    vol=gap(lambda x,y:delta(x)*delta(y))
    assert vol==2*delta(r)*delta(s)>0
    cauchy=gap(lambda x,y:Q(1,prod(x)*prod(y)))
    def cd(t,u):return Q(delta(t)*delta(u),prod(a+v for a,v in product(t,u)))
    assert cauchy==Q(2,size)*cd(b,r)*cd(c,s)>0
    budget=min((sum(x[:-1])+sum(y[:-1])) for x,y in product(A,B))
    chosen=list(A)[0],list(B)[0]
    return dict(left=b,right=c,left_shift=r,right_shift=s,denominator=n,
                atoms=size,per_world=size//2,proper_coarsenings=cnt,term_checks=cnt*size,
                minimum_revealing_cost=str(Q(budget,n)),point=chosen,
                gap_delta=str(Q(vol,n**(k*(k-1)//2+l*(l-1)//2))),
                gap_reciprocal=str(cauchy*n**(k+l)))
if __name__=='__main__':
    original=run((2320,2440,2560,2680),(2330,2450,2550,2670),(-3,-1,1,3),(-4,-1,0,5))
    transfer=run((3100,3270,3630),(1640,1820,2020,2180,2340),(-2,-1,3),(-8,-3,1,4,6))
    tiny=run((30,70),(45,55),(-2,2),(-1,1))
    print(json.dumps(dict(original=original,transfer=transfer,tiny=tiny),indent=2))
