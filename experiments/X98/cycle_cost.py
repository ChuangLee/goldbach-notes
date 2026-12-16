#!/usr/bin/env python3
"""Exact 22 pairing for X93 SEVEN, and resulting high-layer constraints."""
from fractions import Fraction as F
from math import comb
from cycle93 import examples, signed_peak
from cycle_test import single
import json

def coeffs(D,A,eta):
    """Coefficients of H_2(x,1-x)/(x(1-x)) on subintervals."""
    p=signed_peak(D,A,eta)
    breaks={F(1,5),F(2,5),F(89,200),F(1,2)}
    for j in range(1,len(A)-1):
        for r in range(j+1):
            t=j*eta+r*(D-eta)
            for x in (t,1-t):
                if F(1,5)<x<F(1,2):breaks.add(x)
    cuts=sorted(breaks)
    for lo,hi in zip(cuts,cuts[1:]):
        mid=(lo+hi)/2
        def term(j,a,b):
            # The argument is a+bx, hence x or 1-x.
            y=[F(0)]*j
            for r in range(j+1):
                t=j*eta+r*(D-eta)
                if a+b*mid<=t:continue
                for z in range(j):
                    y[z]+=(-1)**r*comb(j,r)*comb(j-1,z)*(a-t)**(j-1-z)*b**z
            return y
        out=[F(0)]*(len(A)-2)
        for n,c in enumerate(A):
            if c:
                for j in range(1,n):
                    for u,q in enumerate(term(j,0,1)):
                        for v,s in enumerate(term(n-j,1,-1)):
                            out[u+v]-=c*comb(n,j)*q*s/p
        val=-sum(c*single((mid,1-mid),n,D,eta) for n,c in enumerate(A) if c)/p
        assert val==mid*(1-mid)*sum(y*mid**j for j,y in enumerate(out))
        yield lo,hi,out

def work(case):
    D=F(case['D'])
    eta=F(case['eta'])
    A=case['coeff']
    r={i['k']:F(i['cut_ratio_ceil_e9'],10**9) for i in case['bounds']}
    P=E=F(0)
    for a,b,C in coeffs(D,A,eta):
        def moment(d):
            return sum(x*(b**(i+1+d)-a**(i+1+d))/(i+1+d) for i,x in enumerate(C))
        if a>=F(89,200):E+=moment(0)
        elif a>=F(2,5):P+=moment(0)
        else:P+=5*moment(1)-moment(0)
    j22=4*P*E+3*E**2/4
    j42=F(16211778443+7592850189,10**12)*r[4]*r[2]
    eps=F(case["sign_error_ceil_e9"],10**9)
    j43=F(2036447265+40482779+9709147064,10**12)*eps*max(r[3],r[4])
    j33=F(350301494338+34,10**12)*r[3]**2
    needed=1-j22-j42-j43-j33
    high=max(b*c for k,b in r.items() for l,c in r.items() if k>=3 and l>=3 and k+l>=8)
    return dict(D=str(D),P=str(P),E=str(E),J22=str(j22),
                j22_upper_e12=-(-j22*10**12//1),high_needed_floor_e12=needed*10**12//1,
                high_max_ceil_e12=-(-high*10**12//1),L1_needed_floor_e12=needed*10**12//high)

if __name__=='__main__':
    from pathlib import Path
    cases=json.loads(Path(__file__).with_name('cycle93.json').read_text())
    assert __debug__ and [(F(c['D']),c['coeff']) for c in cases]==examples
    print(json.dumps([work(c) for c in cases],indent=2))
