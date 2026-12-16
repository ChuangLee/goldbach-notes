#!/usr/bin/env python3
"""A rational lower bound for the new 33 coverage in PAIR, via exact centroids."""
from fractions import Fraction as F
from math import prod
import json
edges=(F(2,11),F(25,128),F(3,14),(F(57,32)-F(1,2)-F(4,7))*4/13,F(7,32))
def A(d):
    return min(1+d,F(57,32)-3*d)-F(1,2)-d/4
def centroid(a,c,high):
    # The weights include a factor two for the two orientations.
    V=F(0)
    M=[F(0)]*6
    for j,s in enumerate([7,32,12,32,7]):
        d=a+j*(c-a)/4
        if high:
            l,r=max(F(1,2)-d,F(2,7)),A(d)/2
        else:
            l,r=F(1,2)-d,min(4*A(d)-2,F(2,7))
        if l>=r:continue
        for i,z in enumerate([1,4,1]):
            e=l+i*(r-l)/2
            y0=max(2*e,F(1,2)+e/4)
            h=A(d)-y0
            x=F(1,2)+d/4+h/3
            y=y0+h/3
            assert h>=0 and 2*d<=x<=(1+d)/2 and 2*e<=y<=(1+e)/2
            volume=(c-a)*s/90*(r-l)*z/6*h**2
            V+=volume
            for k,v in enumerate([d,x-d,1-x,e,y-e,1-y]):M[k]+=v*volume
    if not V:return F(0)
    return V**7/prod(M)
def bound(n):
    mass=0
    for L,R in zip(edges,edges[1:]):
        for j in range(n):
            a=L+j*(R-L)/n;c=a+(R-L)/n
            for high in [True,False]:
                mass+=centroid(a,c,high)*10**22//1
    return dict(split=n,gain_floor_e12=mass//10**10,
        constant_floor_e12=898882414436+4*(mass//10**10))
if __name__=='__main__':
    assert list(edges)==sorted(edges)
    print(json.dumps([bound(n) for n in (1,4,16,64)],indent=2))
