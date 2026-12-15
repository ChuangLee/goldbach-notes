#!/usr/bin/env python3
"""X57。以 u=1−pt 后的幂矩构造独立有理区间。"""
from fractions import Fraction as F
from math import comb,factorial,isqrt
from decimal import Decimal,localcontext
from functools import lru_cache
import json


def beta(j,k):
    return F(factorial(j)*factorial(k),factorial(j+k+1))


def certificate(alpha=F(189,250),coeffs=((0,F(1)),(3,F(4,5))),M=48):
    p=1-alpha
    assert F(0)<p<=F(1,4)
    lo2=2*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(M))
    hi2=lo2+F(2,(2*M+1)*3**(2*M+1))*F(9,8)
    assert 0<lo2<=hi2<1
    @lru_cache(None)
    def a(j):return sum(c*beta(j,k) for k,c in coeffs)
    @lru_cache(None)
    def b(j):return sum(c*d*beta(j,k+i) for k,c in coeffs for i,d in coeffs)
    def geom(f):
        lo=sum(p**j*f(j) for j in range(M+1))
        return lo,lo+p**(M+1)*f(0)/(1-p)
    def series(f,scale,norm):
        lo=sum(p**j*f(j)/j for j in range(1,M+1))
        return lo,lo+norm*scale**(M+1)/(M+1)/(1-scale)
    assert all(c>=0 and k>=0 for k,c in coeffs)
    C=sum(c for k,c in coeffs)
    h=p*a(0)
    ua,va=geom(a)
    ub,vb=geom(b)
    um,vm=series(lambda j:1,p,F(1))
    ud,vd=series(lambda j:b(j)-p*b(j+1),p,b(0))
    uc,vc=series(lambda j:sum(comb(j,k)*a(k)*a(j-k) for k in range(j+1)),2*p,a(0)**2)
    ml,mh=lo2-vm,hi2-um
    Al=p*(ua/2-hi2*a(0))
    Ah=p*(va/2-lo2*a(0))
    diagl=p*((1-hi2)*(b(0)-p*b(1))+ud-vb/4)
    diagh=p*((1-lo2)*(b(0)-p*b(1))+vd-ub/4)
    crossl=p*p*(-a(0)**2+a(0)*ua-vc)
    crossh=p*p*(-a(0)**2+a(0)*va-uc)
    Dl,Dh=diagl+crossl,diagh+crossh
    assert 0<Dl<=Dh
    Bl=(4*p-2*mh)*h-Al-(Ah-Al)
    Bh=(4*p-2*ml)*h-Al
    sDl,sDh=(1-hi2)*Dl,(1-lo2)*Dh
    Q=10**22
    def rootfloor(f):
        return F(isqrt(f.numerator*Q**2//f.denominator),Q)
    lower=Bl-rootfloor(sDh)-F(1,Q)
    upper=Bh-rootfloor(sDl)
    def bound(lo,hi):
        assert lo<=hi
        def dec(v):
            with localcontext() as c:
                c.prec=19
                return str(Decimal(v.numerator)/Decimal(v.denominator))
        return dict(low=dec(lo),high=dec(hi),width=dec(hi-lo))
    return dict(alpha=str(alpha),phi=[[j,str(c)] for j,c in coeffs],terms=M,
        h=str(h),ln2=bound(lo2,hi2),m=bound(ml,mh),A=bound(Al,Ah),
        diagonal=bound(diagl,diagh),cross=bound(crossl,crossh),D=bound(Dl,Dh),
        pre_root=bound(Bl,Bh),sD=bound(sDl,sDh),
        RHS=bound(lower,upper),lower_after_division=bound(lower/(4*C),upper/(4*C)),
        exact_gt_1_over_2000=bool(Bl>F(1,2000) and (Bl-F(1,2000))**2>sDh),
        positive=bool(lower>0),negative=bool(upper<0),
        exact_floor_in_1e15=lower.numerator*10**15//lower.denominator,
        exact_ceiling_in_1e15=-((-upper.numerator)*10**15//upper.denominator))


if __name__=='__main__':
    results=[certificate(),certificate(alpha=F(757,1000)),certificate(coeffs=((0,F(1)),))]
    assert results[0]['exact_gt_1_over_2000']
    print(json.dumps(dict(status='推过/数值',cases=results),indent=2,ensure_ascii=False))
