#!/usr/bin/env python3
"""Rational enclosure of the explicit 22 cost and logarithmic constant for 43."""
from fractions import Fraction as F
import json
def log_box(x,n=16):
    assert x>=1
    z=(x-1)/(x+1)
    lo=2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))

def cost():
    g=log_box(F(111,89))[1]
    p=4*log_box(F(4,3))[1]-log_box(F(2))[0]+log_box(F(89,74))[1]
    assert p>0
    k=4*p*g+F(3,4)*g*g
    t=log_box(F(100,11),32)[1]
    assert t<F(221,100)
    ceil=lambda x:-(-x*10**12//1)
    return dict(k22_ceiling_e12=ceil(k),E_upper_e12=ceil(g),P_upper_e12=ceil(p),
                log100_11_upper_e12=ceil(t))
if __name__=='__main__':print(json.dumps(cost(),indent=2))
