#!/usr/bin/env python3
"""HIGH.md 的整数形状、概率表示、层积分及真实配对。"""
import json
from collections import Counter
from math import factorial, log, pi, prod, tan
from pathlib import Path
from random import Random
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent/"X75"))
from cross_test import tables
from shape_test import partitions, sums


def values(w, J):
    L = sum(w)
    terms = [((-1)**j, L-2*b) for j,b in sums(w) if 2*b < L]
    return [int(len(w)==1)] + [sum(s*t**j for s,t in terms) for j in range(1,J+1)]


def exact():
    out = []
    for k,cap in [(2,35),(3,35),(4,35),(5,30),(6,25),(7,24),(8,21),(9,20)]:
        neg, positive, count = {}, {}, 0
        for L in range(k,cap+1):
            for w in partitions(L,k):
                count += 1
                F = values(w,12)
                for j in range(1,13):
                    if k <= j+1:
                        assert 0<=F[j]<=L**j
                        if k <= j:
                            assert F[j]>=L*F[j-1]
                    if k > j and (k-j)%2==0:
                        assert F[j]==0
                    if k==j:
                        assert F[j]==2**(j-1)*factorial(j)*prod(w)
                    if F[j]<0 and j not in neg:
                        neg[j]=dict(w=w,upper=F[j],lower=L**j)
                    if k>j+1 and F[j]>0 and j not in positive:
                        positive[j]=dict(w=w,upper=F[j],lower=L**j)
        out.append(dict(k=k,total_cap=cap,count=count,first_negative=neg,tail_positive=positive))
    return out


def sample(w,seed,n=50000,J=13):
    k,L=len(w),sum(w)
    rng=Random(seed)
    hits=Counter()
    for _ in range(n):
        x=[rng.expovariate(1) for _ in range(k)]
        s=sum(x)
        limit=max(L*a/(2*b) for a,b in zip(x,w))
        j=k-1
        while s<limit and j<=J:
            j+=1
            s+=rng.expovariate(1)
        hits[j]+=1
    F=values(w,J)
    theory=[F[j]/L**j if k<=j+1 else 0 for j in range(J+1)]
    observed=[sum(hits[q] for q in range(j+1))/n for j in range(J+1)]
    delta=max(abs(a-b) for a,b in zip(theory,observed))
    assert delta<.013
    return dict(w=w,seed=seed,n=n,delta=delta,theory=theory,observed=observed)


def integral(j,k,n=10000):
    h=(pi/2)/n
    def f(u):
        return u**(k-1-j)*(u/tan(u))**j if u else int(k==j+1)
    raw=(f(0)+f(pi/2)+sum((2+2*(i%2))*f(i*h) for i in range(1,n)))*h/3
    return raw*2**k*(-1)**((k-j-1)//2)/(pi*factorial(k-1))


def means():
    out=[]
    for j in range(1,8):
        row={}
        for k in range(j+1,j+16,2):
            M=integral(j,k)
            assert abs(M) <= 2**k/(factorial(j-1)*j**(k-j))
            row[k]=M
        out.append(dict(j=j,M=row))
    assert abs(out[0]['M'][2]-2*log(2))<1e-10
    return out


def real(N,J=7):
    sp,mu,om,pp=tables(N)
    density=1.
    for p in range(2,N+1):
        if sp[p]==p:
            density*=p/(p-1) if N%p==0 else 1-1/(p-1)**2
    scale=2*log(N)**2/(N*density)
    sums_=[Counter() for _ in range(J+1)]
    g=gs=0
    def row(t):
        if not mu[t]:
            return [0.]*(J+1)
        v=t
        w=[]
        while v>1:
            w.append(log(sp[v]))
            v//=sp[v]
        F=values(w,J)
        return [a/log(t)**j for j,a in enumerate(F)]
    lo=(N+3)//4
    hi=3*N//4
    for x in range(lo,hi+1):
        y=N-x
        yp = y+2 if y+2<=hi else lo+(y+2-hi-1)
        if not mu[x]:
            continue
        f,p=row(x),int(om[x]==1)
        h,q=row(y),int(om[y]==1)
        b,r=row(yp),int(om[yp]==1)
        g+=p*q
        gs+=p*r
        u0=v0=0
        for j in range(1,J+1):
            u=f[j] if 2<=om[x]<=j+1 else 0
            v=h[j] if 2<=om[y]<=j+1 else 0
            vp=b[j] if 2<=om[yp]<=j+1 else 0
            assert u-u0>=-1e-10 and v-v0>=-1e-10
            a=sums_[j]
            a['FF']+=f[j]*h[j]
            a['FP']+=f[j]*q
            a['PF']+=p*h[j]
            a['QQ']+=u*v
            a['QP']+=u*q
            a['RR']+=(u-u0)*(v-v0)
            a['RP']+=(u-u0)*q
            a['QQ_shift_2']+=u*vp
            a['tail_abs']+=abs((f[j]-p)*(h[j]-q)-u*v)
            a['tail_one_abs']+=abs((f[j]-p-u)*q)
            u0,v0=u,v
    rows=[]
    for j in range(1,J+1):
        a={k:v*scale for k,v in sums_[j].items()}
        a['H1_limit_expression']=a['QQ']-4*j*(j-1)
        a['H2_limit_expression']=2*j-a['QP']
        a['H1_finite_residual']=a['QQ']-a['FF']+a['FP']+a['PF']-g*scale
        a['H2_finite_residual']=a['FP']-a['QP']-g*scale
        assert abs(a['H1_finite_residual'])<a['tail_abs']+2e-9
        assert abs(a['H2_finite_residual'])<a['tail_one_abs']+2e-9
        rows.append(dict(j=j,**a))
    return dict(N=N,lo=lo,hi=hi,S_to_N=density,nPP=g,gN=g*scale,shift_nPP=gs,rows=rows)


if __name__=='__main__':
    payload=dict(exact=exact(),sampling=[sample(w,493+q) for q,w in enumerate([(1,), (1,6),
                        (2,3,4),(1,2,3,4,5),(1,1,1,1,1,3),(2,4,5,7,8,10,13,23)])],
                 means=means(),real=[real(n) for n in [8192,65536,200002,294912]])
    Path('high_test.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2)+'\n')
    print(sum(r['count'] for r in payload['exact']),max(r['delta'] for r in payload['sampling']))
    for x in payload['real']:
        print(x['N'],x['nPP'],x['shift_nPP'],x['gN'],[r['tail_abs'] for r in x['rows']])
