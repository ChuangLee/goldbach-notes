#!/usr/bin/env python3
"""每个 x 按真实整除、每个 y 取 N−x。python3 -B audit_test.py >audit.json"""
import json,math
from math import gcd,log,isqrt
from fractions import Fraction as Q
from collections import Counter
def check_local():
    trials=0
    for p in (2,3,5,7,11,97):
        for v in range(1,9):
            for t in range(9):
                for s in (1,2,3):
                    z=Q(1,p**(1+s))
                    m=min(v,t)
                    A=sum((-z)**j * p**min(j,v) for j in range(v+1) if min(j,v)<=t)
                    if v<=t:
                        A+=p**v*(-z)**(v+1)/(1+z)
                    B=(1+z)*sum((-z*p)**j for j in range(m+1))-(v<=t)*z*(-z*p)**v
                    assert A*(1+z)==B
                    trials+=1
    return trials

def check_table(N):
    a=.453
    b=.300
    h=.5-a
    delta=.0999
    L=log(N)
    kappa=.014
    D=int(N**a)
    assert b<a-h and .34+delta<a
    spf=[0]*(N+1)
    for p in range(2,isqrt(N)+1):
        if not spf[p]:
            for d in range(p*p,N+1,p):
                if not spf[d]: spf[d]=p
    primes=[]
    mu=[0]*(N+1)
    mu[1]=1
    omega=[0]*(N+1)
    phi=[0]*(N+1)
    phi[1]=1
    for n in range(2,N+1):
        p=spf[n] or n
        if not spf[n]: primes.append(n)
        j=n//p
        mu[n]=-mu[j] if j%p else 0
        omega[n]=1+omega[j]
        phi[n]=phi[j]*(p-(j%p>0))
    def lp(s,d):
        return mu[d]*max(0,s-log(d)/L)
    def Lval(s,n):
        return math.fsum(lp(s,d) for d in range(1,min(n,int(N**s))+1) if n%d==0)
    z0=[(lp(a,d)-lp(b,d))/(a-b) if d else 0 for d in range(D+1)]
    w=[0.]*(D+1)
    sq_miss=[]
    for p in primes:
        if p>D: break
        u=log(p)/L
        if b<u<=a-h:
            c=a-u
            for d in range(1,D//p+1):
                z0[d*p]-=(u-b)/(a-b)*lp(c,d)/c
            actual=Lval(a,p*p)
            miss=actual-(Lval(a,p)-Lval(c,p))
            assert abs(miss-c)<1.e-12 and abs(actual-u)<1.e-12
            sq_miss.append([p,miss])
        if .32<u<.34:
            for d in range(1,D//p+1):
                w[d*p]+=2*lp(delta/2,d)-lp(delta,d)
    def mean(z):
        return math.fsum(z[i]/phi[i] for i in range(1,D+1) if gcd(i,N)==1)
    assert abs(mean(w))>1.e-7
    z=[v-mean(z0)/mean(w)*r for v,r in zip(z0,w)]
    assert abs(mean(z))<1.e-10
    lo=(N+3)//4
    hi=N-lo
    logn=[log(n) if n else 0 for n in range(N+1)]
    J=[0.]*(N+1)
    Z=[0.]*(N+1)
    def psi(t):
        v=(t-.5)/kappa
        if v>=1: return 0.
        if v<=-1: return 1.
        arg=2*v/(1-v*v)
        if arg>700:return 0.
        return 1/(1+math.exp(arg))
    for d in range(1,1+int(N**(.5+kappa))):
        l=(-1)**omega[d]
        for n in range(lo+(-lo%d),hi+1,d):
            J[n]+=l*psi(logn[d]/logn[n])
            if d<=D: Z[n]+=z[d]
    rows=Counter()
    vals=[]
    bound=0.
    for n in range(lo,hi+1):
        k=omega[n]
        p=int(k==1)
        s=.5*(isqrt(n)**2==n)
        t=-J[n] if k>=3 and k%2 else 0.
        b0=Z[n] if k==2 else 0.
        y=Z[n] if k>=3 else 0.
        assert abs(Z[n]-p-b0-y)<2.e-11
        bound=max(bound,abs(J[n]-(p-t+s)))
        assert bound<2.e-11
        if k==2 and spf[n]<=N**(a-h):
            assert abs(Z[n])<1.e-10
            rows['k2cancelled']+=1
        if s: rows['squares']+=1
        if k>=3 and k%2 and not mu[n]: rows['odd_with_repetition']+=1
        vals.append((p,b0,y,t,Z[n],J[n]-s))
    assert rows['odd_with_repetition']>0
    sums=Counter()
    worst=0.
    for (p,b0,y,t,z,j),(P,B,Y,T,Z,J) in zip(vals,reversed(vals)):
        rhs= -t*T-t*Y-y*T
        balance= -t*B-b0*T
        calibrate=j*J-j*Z-z*J+p*Z+z*P
        worst=max(worst,abs(p*P-(rhs+balance+calibrate)))
        sums['g_raw']+=p*P
        sums['three_odd_terms_raw']+=rhs
        sums['balance_raw']+=balance
        sums['calibration_raw']+=calibrate
        if t*Y or y*T or t*T:
            assert not p and not P
            rows['active']+=1
    assert worst<1.e-10
    return dict(N=N,lo=lo,hi=hi,h=h,delta=delta,kappa=kappa,one_end_max=bound,
                two_end_max=worst,old_correction=sq_miss[:3],rows=rows,sums=sums)
if __name__=='__main__':
    print(json.dumps(dict(local_rational=check_local(),tables=[
        check_table(n) for n in (131072,200002,524288,800002)]),indent=2))
