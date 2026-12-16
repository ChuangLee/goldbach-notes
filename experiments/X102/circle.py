"""Exact circle variance, shared-sign Walsh expectation, independent finite Fourier test."""
from collections import defaultdict
from fractions import Fraction
from math import cos, sin, pi, lcm, gcd, fsum
from pathlib import Path
import json, sys

from nonempty import input_table


def variance_num(points,D,W):
    """Return D times (1) with radius 1/(2*W), point addresses on Z/DZ."""
    items=sorted((a,c) for a,c in points.items() if c)
    if not items:
        return 0
    C=sum(c for _,c in items)
    diagonal=sum(c*c for _,c in items)
    doubled=items+[(a+D,c) for a,c in items]
    weighted=0
    right=1
    mass=moment=0
    for i,(a,c) in enumerate(items):
        if right==i:
            right+=1
        elif i:
            mass-=c
            moment-=c*a
        while right<i+len(items) and W*(doubled[right][0]-a)<D:
            b,d=doubled[right]
            mass+=d
            moment+=d*b
            right+=1
        weighted+=c*(D*mass-W*(moment-a*mass))
    val=W*(D*diagonal+2*weighted)-D*C*C
    assert val>=0
    return val


def check(X,M,R,J,h=1):
    D=lcm(*range(R,2*R))
    W=8*X
    mu,_,_=input_table(4*M*R*h)
    entries=[]
    for m in range(M,2*M):
        for r in range(R,2*R):
            if gcd(m,r)>1 or not mu[h*m*r]:
                continue
            for k in range(J,2*J):
                entries.append(((k*pow(m,-1,r))%r*(D//r),h*m*r))
    actual=defaultdict(int)
    positive=defaultdict(int)
    walsh=defaultdict(lambda:defaultdict(int))
    for a,u in entries:
        for b,v in entries:
            t=(a+b)%D
            actual[t]+=mu[u]*mu[v]
            positive[t]+=1
            key=u*v//gcd(u,v)**2
            walsh[key][t]+=1
    A=variance_num(actual,D,W)
    E=sum(variance_num(p,D,W) for p in walsh.values())
    B=variance_num(positive,D,W)
    if len(actual)<=6000:
        # No sorting, independent triangular overlap integral.
        assert A==sum(c*d*(W*max(0,D-W*min(abs(a-b),D-abs(a-b)))-D)
            for a,c in actual.items() for b,d in actual.items())
    def fourth(n):
        re=fsum(mu[u]*cos(2*pi*((a*n)%D)/D) for a,u in entries)
        im=fsum(mu[u]*sin(2*pi*((a*n)%D)/D) for a,u in entries)
        return (re*re+im*im)**2
    def parseval(n):
        v=pi*n/W
        return 2*(sin(v)/v)**2*fourth(n)
    tru=fsum(parseval(n) for n in range(1,4*W+1))
    assert tru<=A/D+1e-6*max(1,A/D)
    K=Fraction(M*R,X)
    unit=X*(J*M*R)**2*(1+J/K)**2
    return dict(X=X,M=M,R=R,J=J,h=h,num_points=len(entries),pair_angles=len(actual),
        walsh_classes=len(walsh),actual=str(Fraction(A,D)),random_mean=str(Fraction(E,D)),
        all_positive=str(Fraction(B,D)),scale=str(unit),
        low_frequency_share=round(tru*D/A,8),actual_over_random=round(A/E,8),
        random_over_scale=round(E/D/float(unit),8))


def check_poisson(N=120,cap=32768):
    """Take asymmetric tent W. The Fourier tail is bounded termwise by 2 K/(a pi^2 cap)."""
    mu,_,_=input_table(N*N)
    a,c=.26,.43
    def weight(s):
        return max(0.,1.-abs(s-c)/a)
    checks=0
    ordinary=primitive=dual=bound=0.
    for u in range(9,17):
        for v in range(13,22):
            if not mu[u] or not mu[v]:
                continue
            h=gcd(u,v)
            raw=fsum(weight(u*j/N) for j in range(1,N//u+1) if (N-u*j)%v==0)
            ordinary+=mu[u]*mu[v]*raw
            if N%h:
                assert raw==0
                continue
            n,m,r=N//h,u//h,v//h
            K=m*r/n
            x0=(n*pow(m,-1,r))%r
            s=mu[h]*mu[h*m*r]
            assert s==mu[u]*mu[v]
            terms=fsum(weight(m*j/n) for j in range(x0,n//m+1,r))
            assert abs(raw-terms)<1e-11
            primitive+=s*terms
            def term(k):
                x=pi*k*a/K
                return cos(2*pi*k*(x0/r-c/K))*(sin(x)/x)**2
            value=a*(1+2*fsum(term(k) for k in range(1,cap+1)))/K
            allowed=2*K/(a*pi*pi*cap)
            assert abs(terms-value)<=allowed+1e-10
            bound+=allowed
            dual+=s*value
            checks+=1
    assert abs(ordinary-primitive)<1e-10 and abs(ordinary-dual)<=bound+1e-9
    return dict(N=N,cap=cap,checks=checks,direct=round(ordinary,9),
                after_gcd=round(primitive,9),after_poisson=round(dual,9),
                truncation_upper=round(bound,9))


if __name__=='__main__':
    data=dict(poisson=check_poisson(),circle=[check(*args) for args in [
        (40,7,8,1), (60,9,10,2), (85,11,12,2), (120,14,13,3), (200,16,19,2),
        (110,13,17,4,2), (200,18,23,3,3)]])
    if sys.argv[1:]==['--verify']:
        assert json.loads(Path(__file__).with_suffix('.json').read_text())==data
        print('ok')
    else:
        print(json.dumps(data,indent=2))
