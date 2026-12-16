#!/usr/bin/env python3
"""python3 -B longpair_cert.py > longpair_cert.json"""
from fractions import Fraction as Q
from math import gcd,log,isqrt
from itertools import permutations
from collections import Counter
from pathlib import Path
import hashlib,json,gzip
def rat(x):
    return dict(r=str(x),v=float(x))
def l2(p,d,e,k):
    h=p+d+e-1
    return [p-(2*k-1)*h,p+k*d-e-(2*k-1)*h,e-2*k*h,d-2*h]
def l3(p,d,e):
    return [1-p-e,4-5*p-6*d-2*e,3-2*p-2*d-3*e]
def logB(x,L=30):
    assert x>1
    y=(x-1)/(x+1)
    t=sum(2*y**j/j for j in range(1,2*L,2))
    return t,t+2*y**(2*L+1)/(2*L+1)/(1-y*y)
def price():
    a,b=Q(1,4),Q(5,19)
    mn,mx=logB(Q(20,19))
    lo=(2196+2128*mn)/289; hi=(2196+2128*mx)/289
    assert Q('7.976304949677')<lo<hi<Q('7.976304949678')
    M,MM=logB(Q(271,250))
    z,r,l,v,k,t=map(Q,['.271','.112','.228','.227','.116','.11'])
    checks=[l2(z,b+r,b+l,1),l2(z,2*r,2*l,1),l2(z,z+2*r,2*l,1),l2(z,2*a,2*v,1),[Q(1,2)-z-k-r,Q(1,2)-z-2*r]]
    assert min(map(min,checks))>0
    J=hi+8-1/(a*b)
    B1=lo+4-J*(b-a)/r
    E2=16*(a-k)*(1/v-1)/r
    B2=((1+MM)/l-1)/r
    assert B1>Q('11.87') and E2<Q('8.10')**2 and B2<Q('33.5') and M>Q('.0805')
    price=Q('7.976305')-Q('.0805')*(2*t*(Q('11.87')-Q('8.10'))-t*t*Q('33.5'))
    assert price<Q('7.94217')
    return dict(polygon=float(hi),m=float(M),B1=float(B1),E=float(E2)**.5,B2=float(B2),strict_upper=rat(price),
        margins=[[str(y) for y in x] for x in checks])
def old_line():
    source=Path(__file__).resolve().parent.parent/'X78'/'cov_weights.json.gz'
    raw=source.read_bytes()
    data=json.loads(gzip.decompress(raw))
    B=132
    triples=[((i,j,B-i-j-e),e) for i in range(4,64) for j in range(i,64) for e in [1,2] if j<=B-i-j-e<64]
    assert len(triples)==630
    z=triples.index(((34,34,63),1))
    def integral(key):
        coeffs=data[key]
        den=sum(c*len(set(permutations(r))) for c,(r,e) in zip(coeffs,triples))
        return Q(6*B*B,den)*coeffs[z]/(8*B*B)
    n=integral('n')
    h=integral('g')
    dot=n*(n-2*h)
    c=Q(69,264)
    d=Q(73,264)
    e=Q(71,132)
    margin=l2(c,d,e,2)
    assert dot>0 and min(margin)>0 and 2*c>Q(17,33)
    return dict(cert_sha256=hashlib.sha256(raw).hexdigest(),index=z,n_raw=data['n'][z],g_raw=data['g'][z],
        n=rat(n),H=rat(h),Gamma=rat(dot),margin=[str(y) for y in margin])
def collisions():
    groups=[]
    for T in [1,210,1024,2310]:
        maxE=0
        for n in range(2,100):
            q=n//gcd(n,T)
            p=[i for i in range(7,39) if gcd(i,n)==1]
            h=list(range(2,12))
            c=Counter(t*pow(i,-1,q)%q for i in p for t in h)
            c2=sum(z*z for z in c.values())
            a=Counter(t*i%q for i in p for t in h)
            assert c2==sum(z*z for z in a.values())
            maxE=max(maxE,c2)
        groups.append(dict(T=T,max_energy=maxE))
    return groups
def real(N):
    # 完整的 pd,e 整除表，q 为单独系数，不预删任何共同因子。
    lo=(N+3)//4; hi=N//4*3
    pa=lambda p: (p*101%7)-3
    pb=lambda d: (d*d*5%11)-5
    pc=lambda e: (e*23%19)-9
    U=int(N**.27); V=int(N**.54)
    left=[0]*(N+1)
    right=[0]*(N+1)
    for p in range(1,U+1):
        for d in range(1,U+1):
            w=pa(p)*pb(d)
            for n in range(lo+(-lo%(p*d)),hi+1,p*d):
                left[n]+=w
    for e in range(1,V+1):
        for n in range(N-hi+((hi-N)%e),N-lo+1,e): right[n]+=pc(e)
    actual=sum(left[x]*right[N-x] for x in range(lo,hi+1))
    count=0;main=0;bad=0;cases=Counter()
    for p in range(1,U+1):
        for d in range(1,U+1):
            f=p*d
            for e in range(1,V+1):
                r1=gcd(p,e);r2=gcd(d,e//r1);r=r1*r2
                assert r==gcd(f,e)
                b=pa(p)*pb(d)*pc(e)
                if N%r:continue
                pp=p//r1;dd=d//r2;n=e//r
                assert gcd(pp,r2*n)==gcd(dd,n)==1
                x0=(N//r*pow(pp*dd,-1,n)%n)*f
                per=f*n
                assert x0%f==0 and (N-x0)%e==0
                num=(hi-x0)//per-(lo-1-x0)//per
                cases[str((r1>1,r2>1))]+=1
                count+=num*b
                if r==1:bad+=num*b
                main+=(hi-lo+1)*b/per
    assert count==actual and bad!=actual
    return dict(N=N,U=U,V=V,actual=actual,by_crt=count,dropped_common_factor=bad,main=main,cases=cases)
def main():
    tests=[]
    for p,d,e,k in [('.27','.27','.54',2),('.44','.11','.55',0),('.271','.273','.544',2),('.271','.495','.456',1)]:
        fs=l2(Q(p),Q(d),Q(e),k) if k else l3(Q(p),Q(d),Q(e))
        assert min(fs)>0
        tests.append(dict(p=p,d=d,e=e,k=k,margins=[str(y) for y in fs]))
    assert min(l2(Q(3,11),Q(3,11),Q(6,11),2))==0
    assert min(l3(Q(4,9),Q(1,9),Q(5,9)))==0
    return dict(prices=price(),old=old_line(),tests=tests,collisions=collisions(),
                real=[real(n) for n in (32768,37800,65534,100002,262144)])
print(json.dumps(main(),indent=2))
