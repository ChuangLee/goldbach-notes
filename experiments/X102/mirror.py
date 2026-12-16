"""Finite MIRROR identities. The small X values test the algebra with explicit T, D."""
from math import fsum, log, gcd
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import json,sys


def arithmetic(Y):
    mu=[1]*(Y+1)
    primes=[]
    isp=[True]*(Y+1)
    Lam=[0.]*(Y+1)
    sf=list(range(Y+1))
    sign=[1]*(Y+1)
    for p in range(2,Y+1):
        if not isp[p]:
            continue
        primes.append(p)
        pp=p
        while pp<=Y:
            Lam[pp]=log(p)
            pp*=p
        for d in range(p,Y+1,p):
            isp[d]=False
            mu[d]*=-1
        for d in range(p*p,Y+1,p*p):
            mu[d]=0
        # Deterministic multiplicative comparison on exactly the same coordinates.
        neg=((len(primes)+1)*1103515245+12345)%2147483648 < 1073741824
        pp=p
        while pp<=Y:
            if neg:
                for d in range(pp,Y+1,pp):
                    sign[d]*=-1
            pp*=p
        pp=p*p
        while pp<=Y:
            for d in range(pp,Y+1,pp):
                sf[d]//=p*p
            pp*=p*p
    return mu,Lam,sf,sign


def verify_labels(sf,Y):
    worst=[0,0]
    for kind in (0,1):
        # Compare the sum and nonzero difference labels as ordered pairs.
        seen=set()
        counts=Counter()
        for x in range(1,Y+1):
            for y in range(x+1 if kind else 1,Y+1):
                h=y-x if kind else x+y
                d=gcd(x,y)
                u,w=sf[x//d],sf[y//d]
                s,t=round((x//d//u)**.5),round((y//d//w)**.5)
                v=u*w
                assert v==sf[x]*sf[y]//gcd(sf[x],sf[y])**2
                q=h//d
                r=u*s*pow(t,-1,q)%q if q>1 else 0
                assert (r*r-(v if kind else -v))%q==0
                key=(h,d,u,w,r,x.bit_length() if kind else 0)
                assert key not in seen
                seen.add(key)
                counts[h,v]+=1
        worst[kind]=max(counts.values())
    return worst


def corr(f,a,b,c):
    return fsum(f[i]*f[i+a]*f[i+a+b]*f[i+a+b+c] for i in range(len(f)-a-b-c))


def cube(f):
    total=0.
    for h in range(len(f)):
        g=[f[x]*f[x+h] for x in range(len(f)-h)]
        for k in range(len(g)):
            u=fsum(g[x]*g[x+k] for x in range(len(g)-k))
            total+=u*u*(1+(h>0))*(1+(k>0))
    return total


def moments(f,g):
    exact=distinct=0.
    for n in range(len(f)+len(g)-1):
        z=[f[i]*g[n-i] for i in range(max(0,n-len(g)+1),min(n+1,len(f)))]
        p1,p2,p3,p4=(fsum(t**j for t in z) for j in range(1,5))
        exact+=p1**4
        distinct+=p1**4-6*p1*p1*p2+3*p2*p2+8*p1*p3-6*p4
    return exact,distinct


def test_case(X,T,forced_D=0,twist=False):
    Y=2*X
    D=forced_D or int(X**.05)
    mu,Lam,sf,sign=arithmetic(Y)
    F,U=[0.]*(Y+1),[0.]*(Y+1)
    for m in range(1,Y+1):
        for e in range(2,Y//m+1):
            arr=F if m>D else U
            arr[m*e]+=mu[m]*log(e)
    assert max(abs(F[i]+U[i]-Lam[i]) for i in range(1,Y+1))<2e-11
    if twist:
        F=[a*b for a,b in zip(F,sign)]
    f,g=F[X//8:X//4+1], F[3*X//4:15*X//8+1]
    exact,distinct=moments(f,g)
    ks=[k for k in product(range(-T,T+1),repeat=4) if sum(k)==0 and any(k)]
    all_ordered=main=omitted=same_order=0.
    count=0
    plane_free=plane_closed=0.
    u3=cube(f)
    for x,y,z in combinations(range(1,len(f)),3):
        a,b,c=x,y-x,z-y
        A=corr(f,a,b,c)
        J=corr(g,c,b,a)
        value=A*J
        all_ordered+=value
        if a==c:
            plane_closed+=A*A
        if a==b:
            plane_free+=A*A
        if all(abs(k[1]*x+k[2]*y+k[3]*z)>T for k in ks):
            count+=1
            main+=value
            same_order+=A*corr(g,a,b,c)
        else:
            omitted+=value
    assert abs(24*all_ordered-distinct)<1e-9*(1+exact+abs(distinct))
    assert abs(24*(main+omitted)-distinct)<1e-9*(1+exact+abs(distinct))
    assert plane_closed<=u3+1e-9
    f9=lambda v:round(v,9)
    return dict(X=X,T=T,D=D,forced_D=bool(forced_D),multiplicative_twist=twist,
                generic_count=count,moment_over_X4=f9(exact/X**4),
                distinct_over_X4=f9(distinct/X**4),generic_24_over_X4=f9(24*main/X**4),
                same_order_24_over_X4=f9(24*same_order/X**4),
                omitted_24_over_X4=f9(24*omitted/X**4),U3_A_8_over_X4=f9(u3/X**4),
                palindromic_over_U3=f9(plane_closed/u3),AP_over_U3=f9(plane_free/u3))


if __name__=='__main__':
    data=dict(max_label_multiplicity_at_Y_256=verify_labels(arithmetic(256)[2],256),
              tests=[test_case(*args) for args in [
               (128,1),(256,1),(256,1,3),(256,1,3,True),(512,2,5),(512,2,5,True)]])
    if sys.argv[1:]==['--verify']:
        assert json.loads(Path(__file__).with_suffix('.json').read_text())==data
        print('ok')
    else:
        print(json.dumps(data,indent=2))
