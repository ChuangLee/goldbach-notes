"""FULL-QUOTIENT，ASSIGNMENTS 和 COEFFICIENT 的有限可重放检查。"""
import cmath
import json
import math
import random
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

@lru_cache(None)
def units(q):
    return tuple(i for i in range(q) if math.gcd(i,q)==1)

def phi(q):
    return len(units(q))

def local(N,d,v):
    k=math.gcd(N,d)
    return F(int(math.gcd(v,d)==k),phi(d//k))

def centered(N,d,v,a):
    return int((a*v-N)%d==0) - int(math.gcd(a,d)==1)*local(N,d,v)

def covariance(N,d,e,a,b,remove_gcd=False):
    if math.gcd(a,d)>1 or math.gcd(b,e)>1:
        return F(0)
    g=math.gcd(d,e)
    h=g if remove_gcd else g//math.gcd(g,N)
    return F(g,d*e)*(int((a-b)%h==0)-F(1,phi(h)))

def verify_crt(nmod,totals):
    first=None
    count=0
    errmax=F(0)
    # 每个 lcm 周期的精确计数与子窗地板误差。
    for N in totals:
        allowed=[i for i in range(1,12) if math.gcd(i,N)==1][:4]
        for d,e in product(range(1,nmod+1),repeat=2):
            period=math.lcm(d,e)
            for a,b in product(allowed,repeat=2):
                value=F(0)
                avg=covariance(N,d,e,a,b)
                for v in range(1,period+1):
                    value += centered(N,d,v,a)*centered(N,e,v,b)
                    if v==period//2:
                        errmax=max(errmax,abs(value-v*avg))
                assert value==period*avg, (N,d,e,a,b,value,avg)
                if first is None and avg != covariance(N,d,e,a,b,True):
                    first=dict(N=N,d=d,e=e,a=a,b=b,correct=str(avg),wrong=str(covariance(N,d,e,a,b,True)))
                count+=1
    assert first and errmax<=4
    return dict(checked=count,first_wrong_gcd=first,max_short_error=str(errmax))

def verify_masked(cases):
    out=[]
    for N,Q,T,d,e,a,b in cases:
        assert math.gcd(Q*T,d*e)==math.gcd(Q*T,N)==math.gcd(Q*T,a*b)==1
        g=math.gcd(Q,T)
        period=math.lcm(Q,T,d,e)
        weight=0
        exact=F(0)
        for v in range(period):
            if (a*v-N)%d or (b*v-N)%e:
                continue
            weight+=1
            exact += (int((a*v-N)%Q==0)-F(1,Q))*(int((b*v-N)%T==0)-F(1,T))
        theory=weight*F(g,Q*T)*(int((a-b)%g==0)-F(1,g))
        assert exact==theory
        out.append(dict(args=[N,Q,T,d,e,a,b],period=period,allowed=weight,
                        covariance=str(exact/period)))
    return out

def residue_test():
    N=10
    # 3∤N，两单位类在真实局部筛和只读 gcd 的模型中行为不同。
    chi=lambda n:(0,1,-1)[n%3]
    true=sum(F(3,2)*chi(v) for v in range(3) if (N-v)%3)/3
    passive=sum((F(3,2) if v==0 else F(3,4))*chi(v) for v in range(3))/3
    assert true==-F(1,2) and passive==0
    return dict(N=N,local_presieve=str(true),gcd_only=str(passive))

def filter_exact(coeffs,b,r,s):
    assert r<s
    def B(t):
        return sum(F(coeffs[j])*t**(j-1) for j in range(1,len(coeffs),b))
    return (B(r)-(r/s)**b*B(s))/(1-(r/s)**b)

def filter_numeric(coeffs,b,r,s):
    def B(t):
        answer=0j
        for j in range(b):
            omega=cmath.exp(2j*math.pi*j/b)
            answer += sum(c*(t*omega)**k for k,c in enumerate(coeffs))/omega
        return answer/(b*t)
    return (B(r)-(r/s)**b*B(s))/(1-(r/s)**b)

def roots_test():
    state=random.Random(9096)
    loss=0.0
    for i in range(160):
        coeffs=[0]+[state.randrange(100) for j in range(26)]
        if i%2==0:
            coeffs[1]=0
        b=i%8+1
        r=F(1,7)
        s=F(2,7)
        exact=filter_exact(coeffs,b,r,s)
        numeric=filter_numeric(coeffs,b,float(r),float(s))
        loss=max(loss,abs(float(exact)-numeric))
        assert exact<=coeffs[1]
    assert loss<1e-10
    # D4 的有理下界。第 4 项以后，绝对负项逐次至多乘 1/2。
    partial=sum((1-F(2)**(4*(j-1)))/(1-F(1,16))/math.factorial(4*j) for j in range(5))
    nextabs=(F(2)**16-1)/(1-F(1,16))/math.factorial(20)
    lo,hi=partial-2*nextabs,partial
    assert F(9995,10000)<lo<hi
    counter=[0,1,0,1000]
    missed=filter_exact(counter,1,F(1,5),F(2,5))
    assert missed<0
    return dict(checked=160,max_floating_error=loss,D4=[str(lo),str(hi)],
                fixed_radius_miss=dict(polynomial=counter,filter=str(missed)))

def actual_layer(N):
    # 素数和无权示例。对每个 k，直接分解 N-p 后按 Ω 计数。
    spf=list(range(N+1))
    for p in range(2,math.isqrt(N)+1):
        if spf[p]==p:
            for i in range(p*p,N+1,p):
                if spf[i]==i: spf[i]=p
    coeffs=[0]*(N.bit_length()+1)
    for p in range(N//4+1,N//2+1):
        if spf[p]!=p: continue
        m=N-p
        k=0
        while m>1:
            k+=1
            m//=spf[m]
        coeffs[k]+=1
    value=filter_exact(coeffs,4,F(1,3),F(2,3))
    assert value<=coeffs[1]
    coeffs[1]=0
    no_primes=filter_exact(coeffs,4,F(1,3),F(2,3))
    assert no_primes<=0
    return dict(N=N,actual_k0=int(value-no_primes),lower=float(value),drop_primes=float(no_primes))

if __name__=="__main__":
    print(json.dumps(dict(
        version=1,
        crt=verify_crt(10,(2,6,10,18)),
        crt_unseen=verify_crt(12,(42,70,128)),
        masked=verify_masked([(6,7,7,2,3,5,11),(30,11,11,6,10,7,7),
                              (30,11,13,6,5,7,7),(22,13,13,3,5,3,7)]),
        local_bias=residue_test(),roots=roots_test(),
        actual=[actual_layer(n) for n in (10024,201042,880018)]
    ),indent=2))
