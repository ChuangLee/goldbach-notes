"""逐项核对 RESIDUE.md 的有限整数等式。只用标准库。"""
from fractions import Fraction as F
from math import gcd, lcm
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json


@lru_cache(None)
def phi(n):
    return sum(gcd(x,n)==1 for x in range(n))


def kappa(n):
    return F(phi(n),n)


def test_congruence(cnt, errors):
    # R4 取 B'≡A (mod r)，直接穷举商 m。负向 Q 与 y₀=0 都覆盖。
    for r in range(1, 24):
        units = [s for s in range(r) if gcd(s,r)==1]
        for Q in [-36, 35, 42]:
            for sign in [-1,1]:
                for a in range(r):
                    y0=Q+sign*a
                    e=gcd(y0,r)
                    q=r//e
                    yi=pow(y0//e,-1,q)
                    for B in units:
                        for c in units:
                            ci=pow(c,-1,r)
                            for m in range(r):
                                x=ci*B*(Q+sign*B*m)%r
                                valid=(B*m-a)%r==0
                                v=x//e*yi%q
                                check=x%e==0 and (B-v*c)%q==0
                                assert check==valid, (r,Q,sign,a,B,c,m,x)
                                cnt['R4']+=1
                                if not valid and gcd(x,r)==e:
                                    errors.setdefault('drop_multiplier_condition',
                                        dict(r=r,Q=Q,sign=sign,a=a,B=B,c=c,m=m,x=x,e=e,q=q,v=v))
                                if not valid and x%e==0 and gcd(x,r)!=e:
                                    errors.setdefault('drop_unit_condition',
                                        dict(r=r,Q=Q,sign=sign,a=a,B=B,c=c,m=m,x=x,e=e,q=q,v=v))
        # A m ≡ B' m 不能反推 A≡B'。
        for A in units:
            for B in units:
                for m in range(1,r):
                    if A!=B and (A-B)*m%r==0:
                        errors.setdefault('cancel_nonunit',dict(r=r,A=A,B=B,m=m))


def test_mapping(cnt, errors):
    for r in range(1, 31):
        for X in [1,2,6,12,35,48,105]:
            for U in range(1,X+1):
                if X%U: continue
                kg=kappa(gcd(r,U))
                for e in range(1,r+1):
                    if r%e or gcd(e,U)!=1: continue
                    q=r//e
                    U1=lcm(U,q)
                    assert kappa(U1)==kappa(U)*kappa(q)/kg
                    allowed=[]
                    for i in range(r):
                        for u in range(1,X+1):
                            if gcd(u,U)>1 or gcd(u+i*X,r)!=e: continue
                            w=(u+i*X)//e
                            allowed.append(w)
                            for h in [-1,0,2]:
                                assert u+(i+h*r)*X==e*(w+h*q*X)
                    assert allowed==[w for w in range(1,q*X+1) if gcd(w,U1)==1]
                    for T in [47, 121]:
                        lhs=(r*r*kg/phi(q))/(kappa(U)*X*T*T)
                        rhs=1/(kappa(U1)*q*X*F(T,r)**2)
                        assert lhs==rhs
                        cnt['R10']+=1
                    cnt['R9']+=1
                    if gcd(U,r)>1 and len(allowed)>0 and kappa(U1)!=kappa(U)*kappa(q):
                        errors.setdefault('drop_kappa_g',
                           dict(r=r,X=X,U=U,e=e,q=q,actual=len(allowed),
                                naive=str(kappa(U)*kappa(q)*q*X)))
                    M0=r*X*6
                    for w in [1,2,3,7]:
                        lhs=[t for t in range(1,X+1) if gcd(t,M0)==gcd(e*w,M0)]
                        rhs=[e*v for v in range(1,X//e+1) if gcd(v,M0//e)==gcd(w,M0//e)]
                        assert lhs==rhs, (X,e,w,M0)
                        cnt['R12']+=1


def test_local(cnt):
    # 显式求和 p^k 上的所有频率，不预先消去高素数幂。
    def c(x,p,H):
        z=H//gcd(x,H)
        return F(1) if z==1 else (-F(1,p-1) if z==p else F(0))
    for p in [2,3,5,7,11,13,17,19]:
        for j in [1,p,p**2,2*p+1]:
            f=sum(c(u,p,p)*c(-u,p,p)*c(-j*u,p,p) for u in range(p))
            assert f==(F(p,p-1) if j%p==0 else 1-F(1,(p-1)**2))
            cnt['R7_prime_ordinary']+=1
        for k in range(1,8):
            H=p**k
            if H>160: break
            for j in [H, 2*H, -H]:
                unit_freq=[c(x,p,H) for x in range(H)]
                for v in range(H):
                    f=sum(unit_freq[u]*unit_freq[(w-u)%H]*unit_freq[(-j*u-w*v)%H]
                          for u in range(H) if unit_freq[u]
                          for w in range(H) if unit_freq[(w-u)%H])/H
                    assert f==F(p,p-1)*int(gcd(v,H)==1)/phi(H)
                    cnt['R7_prime_powers']+=1


def main():
    cnt=Counter()
    errors={}
    test_congruence(cnt,errors)
    test_mapping(cnt,errors)
    test_local(cnt)
    assert len(errors)==4
    report={'checks':dict(cnt), 'negative_controls':errors, 'status':'ok'}
    out=json.dumps(report, ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    Path(__file__).with_suffix('.json').write_text(out)
    print(out,end='')


if __name__=='__main__':
    main()
