#!/usr/bin/env python3
"""Upper price for the reserved region, all integer arithmetic."""
from inverse93 import log_bounds, F
import json
def ceil(a,b):
    return (a+b-1)//b
def upper(g,p,q=1<<40):
    assert g%200==0
    # unit 1/g. For t > (1-p)/2 use w <= 2-4t by FACTOR.
    assert 7*g==50*p
    lower=3*g//8
    high=ceil(7*g,15)
    step=ceil(5*g,11)
    costs=[]
    def bound_log(a,b):
        # upper bound q*log((1+z)/(1-z)) at z=a/b
        z=ceil(a*q,b)
        z2=ceil(z*z,q)
        term=z
        total=0
        for k in range(1,17,2):
            total+=ceil(term,k)
            term=ceil(term*z2,q)
        return 2*(total+ceil(term*q,17*(q-z2)))
    L=[0]*(g+1)
    for z in range(2*p+1,g+1):
        L[z]=bound_log(z-2*p,z)
    for cut in (3*g//8,g//4):
        cost=0
        for t in range(lower,min(high,step)):
            w=min(cut,2*g-4*t if 2*t>=g-p else g)
            if 3*w<g-t-1:continue
            for x in range(max(p,g-t-2*w-2),min(w,g-t-2*p)):
                hi=g-t-x;lo=hi-2
                if lo>=2*w or hi<=2*p:continue
                logmax=L[hi]
                if (2*w-lo)*hi<(hi-2*p)*lo:
                    logmax=min(logmax,bound_log(2*w-lo,lo))
                cost+=ceil(g*logmax,3*t*x*lo)
        costs.append(F(cost,q))
    a,b=costs
    val=F(81127904,10**9)-a*log_bounds(F(3))[1]-b*log_bounds(F(5,3))[1]
    return dict(grid=g,u_cut=str(F(p,g)),masses_upper_e9=[-(-m*10**9//1) for m in costs],margin_lower_e9=val*10**9//1)
if __name__=='__main__':
    out=[upper(g,7*g//50) for g in (1000,2000,4000,8000)]
    print(json.dumps(out,indent=2))
    assert out[-1]['margin_lower_e9']>0
