#!/usr/bin/env python3
"""A four-layer inverse inequality. Exact rational bounds, no dependencies."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as multisets
from math import factorial
import json

def log_bounds(x, n=50):
    assert x>=1
    z=(x-1)/(x+1)
    lo=2*sum(z**k/k for k in range(1,2*n,2))
    return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))

def count_integral(c, n=19):
    # Lower bound for int_C #{t_i>c} dnu_3.
    T=1-2*c
    L=log_bounds(1/T)[0]
    return 2*sum(T**k*(F(1,k**2)+L/k) for k in range(1,2*n,2))

def q_upper(Z, n=28):
    # Put u=4*t_max-1, x_j=1-4*t_j on the three smaller pieces.
    # Sum the absolutely positive geometric series of prod_j (1-x_j)^-1.
    # For degree m the complete homogeneous polynomial is <= u^m.
    mmax=n
    ratio=[F(sum(factorial(i)*factorial(j)*factorial(m-i-j)
              for i in range(m+1) for j in range(m-i+1)),factorial(m+2)) for m in range(n)]
    # For 1/(1+u), truncate at positive sign.
    q0=sum(ratio[m]*sum((-1)**j*Z**(m+j+3)/(m+j+3) for j in range(2*n+1)) for m in range(n))/6
    rem=Z**(mmax+3)/(12*(mmax+3)*(1-Z*Z))
    return min(4*(q0+rem),(log_bounds((1+Z)/(1-Z))[1]/2-Z)/3)

def bounds(tau):
    d=1-tau
    assert F(3,8)<=d<=F(9,20)
    # pi/4 = arctan(1/2)+arctan(1/3). Both series end with a positive term.
    pi=4*sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for k in (2,3) for j in range(21))
    V=pi*pi/12
    P=count_integral(F(1,4));H=count_integral(d)
    assert 2*V<P and H<2*V and 2*V-H<1
    q=q_upper(4*d-1)
    W=log_bounds(F(3))[1]; w=log_bounds(tau/d)[1]
    # 4V-P-H+(P-2V)(2V-H)=(2V-H)-(P-2V)*(1-(2V-H)).
    g=(1-(2*V-H))*(1+P-2*V)-w*(W+q)
    return {'tau':str(tau),'nu3_upper_e9':-(-V*10**9//1),
        'P_lower_e9':P*10**9//1,'H_lower_e9':H*10**9//1,'q_upper_e9':-(-q*10**9//1),
        'g_lower_e9':g*10**9//1}

def algebra():
    signatures=[(2,0),(3,0),(2,1),(3,1),(2,2)]
    for (p,h),(a,b) in multisets(signatures,2):
        assert 4-p-h>=0 and 4-a-b>=0
        assert 8-2*(4-p-h)-2*(4-a-b)-p*b-a*h==(p-2)*(2-b)+(a-2)*(2-h)>=0
    checks=0
    for base in (31,43,59):
        for t in multisets(range(1,(base+1)//2),4):
            if sum(t)!=base:continue
            checks+=1
            c=[-1]*4
            for i,j in combinations(range(4),2):
                if 2*(t[i]+t[j])<base:
                    c[i]+=1;c[j]+=1
            for cut in (F(1,4),F(2,5)):
                assert -sum(v for v,k in zip(c,t) if k>cut*base)==int(2*(t[0]+t[3])>base and t[2]<cut*base<t[3])
    return checks

if __name__=='__main__':
    data={'checks':algebra(),'bounds':[bounds(x) for x in (F(11,20),F(59,100),F(597,1000),F(3,5),F(5,8))]}
    assert data['bounds'][2]['g_lower_e9']>2970000
    assert data['bounds'][3]['g_lower_e9']>12920000
    print(json.dumps(data,indent=2))
