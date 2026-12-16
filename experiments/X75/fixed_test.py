#!/usr/bin/env python3
"""有限实地址检查。测试恒等式、正筛替换、错位反例，不外推隐常数。"""
from itertools import product
from math import prod, log, gcd, lcm, sqrt, exp, ceil
from fractions import Fraction
from pathlib import Path
import json
from cross_test import tables

def divisors(n):
    return [d for d in range(1,n+1) if n%d==0]

def prime_factors(n, sp):
    fac=[]
    while n>1:
        fac.append(sp[n])
        n//=sp[n]
    return fac

def poly_test(cut, marks, t):
    sp,mu,omega,pp=tables(cut)
    phi=[0]+[sum(gcd(b,k)==1 for b in range(1,k+1)) for k in range(1,cut+1)]
    roots=(2,3)
    f=lambda b:(7*b*b+11*b+3)%17-8
    expect=Fraction()
    max_err=Fraction()
    for bits in product((0,1),repeat=len(marks)):
        chosen=roots+tuple(p for b,p in zip(bits,marks) if b)
        w=prod((1-t) if b else t for b in bits)
        eligible=[n for n in range(1,cut+1) if all(n%p for p in chosen)]
        gram=sum(Fraction(mu[a]*mu[b]*f(a)*f(b),lcm(a,b)) for a in eligible for b in eligible)
        diag=sum(Fraction(mu[g]**2*phi[g],g*g)*sum(Fraction(mu[a]*f(g*a),a) for a in eligible if a*g<=cut and gcd(a,g)==1)**2 for g in eligible)
        max_err=max(max_err,abs(diag-gram))
        assert gram==diag and gram>=0
        expect+=w*prod(1-Fraction(1,p) for p in chosen)*gram
    physical=Fraction()
    base=[n for n in range(1,cut+1) if all(n%p for p in roots)]
    for a in base:
        for b in base:
            m=lcm(a,b)
            local=prod(t if m%p==0 else 1-(1-t)/p for p in marks)
            physical+=prod(1-Fraction(1,p) for p in roots)*local*Fraction(mu[a]*mu[b]*f(a)*f(b),m)
    assert physical==expect
    return dict(cut=cut,marks=marks,formal=[expect.numerator,expect.denominator],direct=[physical.numerator,physical.denominator],
                max_diff=int(max_err),subsets=2**len(marks))

def check_edge_branches():
    # 第二个根取非零类。若该素数已在除数中，条件相容性须重算。
    for p,N,b in ((5,1024,5),(7,1024,7),(11,2002,11)):
        y_root=N%p
        actual=Fraction(sum(v%b==0 and (N-v)%p==0 for v in range(p)),p)
        product_density=Fraction(1,b*p)
        assert product_density!=actual
        yield dict(p=p,N=N,root=y_root,actual=str(actual),independent=str(product_density))

def cap_test(t=Fraction(7,10)):
    worst=0.0
    count=0
    from math import comb
    for R in (3,7,53,117):
        m0=ceil(3*log(R)/log(1/t))
        for k in range(0,2*m0+3):
            ub=sum(comb(k,j)*(1/t-1)**j for j in range(0,min(k,m0)+1))
            truth=min((1/t)**k,R**3)
            assert truth<=ub
            count+=1
            worst=max(worst,float(ub/truth))
    return dict(count=count,worst_ratio=worst)

def dual_factors(N,s):
    sp,mu,omega,pp=tables(N)
    def W(u):
        return (1-u*u/64)**5 if abs(u)<=8 else 0.
    def kernel(x,d):
        return s*W((log(d)-.5*log(x))/s)
    cnt=0
    max_abs=0.
    failures=[]
    q_yes=0
    for x in range(N//4,3*N//4+1):
        if not mu[x] or omega[x]<2 or gcd(x,N)>1:
            continue
        P=pp[x]
        q=sp[x] if sp[x]<=5 else 1
        v=x//(q*P)
        def F(b):
            return kernel(x,b)-(kernel(x,q*b) if q!=1 else 0.)
        Orig=sum(mu[d]*kernel(x,d) for d in divisors(x))
        peeled=sum(mu[d]*F(d) for d in divisors(x//q))
        L=sum(mu[b]*F(v//b) for b in divisors(v))
        H=sum(mu[b]*F(P*b) for b in divisors(v))
        switched=mu[v]*L-H
        moved=mu[v]*L-sum(mu[b]*F(P*b+1) for b in divisors(v))
        max_abs=max(max_abs,abs(Orig-peeled),abs(Orig-switched))
        assert abs(Orig-peeled)<1e-11 and abs(Orig-switched)<1e-11
        if abs(moved-Orig)>1e-3 and len(failures)<1:
            failures.append(dict(x=x,y=N-x,q=q,P=P,v=v,direct=Orig,switch=switched,moved=moved))
        q_yes+=int(q!=1)
        cnt+=1
    assert failures
    return dict(N=N,s=s,real_rows=cnt,peeled_prime=q_yes,max_abs=max_abs,moved_witness=failures[0])

def hinge(t):
    if t<=1:return 0.
    if t>=2:return 1.
    x=t-1.
    return 6*x**5-15*x**4+10*x**3

def line_sum(N,T):
    sp,mu,omega,pp=tables(N)
    logs=[0]+[log(n) for n in range(1,N+1)]
    L=[0.]*(N+1)
    A=L.copy()
    B=L.copy()
    Q=L.copy()
    row_sum=0.
    count=0
    for x in range(2,N+1):
        if sp[x]==pp[x]:
            L[x]=logs[pp[x]]
    for m in range(1,N+1):
        if not mu[m]:continue
        for x in range(m,N+1,m):
            t=logs[m]-.5*logs[x]
            A[x]-=t*mu[m]*(1-hinge(t/T))
            B[x]-=t*mu[m]*hinge(t/T)
    for x in range(2,N+1):
        assert abs(A[x]+B[x]-L[x])<2e-11
    I=range((N+3)//4,3*N//4+1)
    def dot(a,b):
        return sum(a[x]*b[N-x] for x in I)
    cal=dot(A,L)+dot(L,A)-dot(A,A)
    err=dot(L,L)-cal-dot(B,B)
    assert abs(err)<1e-7
    for n in range(1,int(sqrt(N)*exp(-T))+1):
        for m in range(int(n*exp(2*T))+1,N//n+1):
            x=m*n
            if x not in I or not mu[m]:continue
            t=logs[m]-.5*logs[x]
            row_sum-=mu[m]*t*hinge(t/T)*B[N-x]
            count+=1
    assert abs(row_sum-dot(B,B))<1e-7
    return dict(N=N,T=T,LL=dot(L,L),short_cal=cal,long_bilinear=dot(B,B),by_direction=row_sum,
                discrepancy=err,directions_used=count)

if __name__=="__main__":
    out={"F9":cap_test(),"F13":[poly_test(52,[5,7,11,13],Fraction(7,10)),poly_test(64,[7,13,19,23],Fraction(3,4))],
         "root_errors":list(check_edge_branches()),"F16":[dual_factors(8192,.7),dual_factors(10010,.9),dual_factors(12002,.8)],
         "F2_algebra":[line_sum(N,T) for N,T in ((32768,.35),(60006,.4),(123458,.33))]}
    Path("fixed_test.json").write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n")
    print(out["F9"],out["F13"])
    print([(row["N"],row["real_rows"],row["max_abs"]) for row in out["F16"]])
    print([(row["N"],row["discrepancy"]) for row in out["F2_algebra"]])
