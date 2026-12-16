#!/usr/bin/env python3
"""X55 幂兼容与清分母闭环。T=2 只验代数实现，未给素性判定赋予舍入精度。"""
from fractions import Fraction as F
from math import factorial,lcm
from kernel import atan_inv,compile_polynomial,geometric,local_values,primes
import json


def check(T=2,w=4):
    M=1<<w
    Da,Dm=2*T,3*T*T
    pi=16*atan_inv(5,T)-4*atan_inv(239,T)
    log2=2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(T))
    def logs(z):
        return sum((-1)**(k-1)*z**k/k for k in range(1,T+1))

    def sides(j,m):
        z=F(m,2**j)
        G=geometric(1-z/2,T)/2
        L=j*log2+logs(F(1,2))+logs((2*z-3)/3)
        C=(j+1)*log2
        return G,geometric(1-L/C,T)/C

    def point(j,m,a):
        G,J=sides(j,m)
        arg=2*pi*a*G/(2**j)
        return J*sum((-1)**h*arg**(2*h)/factorial(2*h) for h in range(T+1))

    def build(j,h):
        def f(m):
            G,J=sides(j,m)
            return (-1)**h*J*(2*pi*G/(2**j))**(2*h)/factorial(2*h)
        return f

    ia=[compile_polynomial(lambda a:a**(2*h),w,Da) for h in range(T+1)]
    lookup_a=ia[0][1]
    assert all(lookup_a==Fh for _,Fh in ia)
    aff=[local_values(w,lookup_a,a) for a in range(M)]
    centers={}
    common=1
    for j in range(1,w):
        mi=[compile_polynomial(build(j,h),w,Dm) for h in range(T+1)]
        lookup_m=mi[0][1]
        assert all(lookup_m==Fh for _,Fh in mi)
        center=[[sum(x[0][i]*y[0][k] for x,y in zip(mi,ia))
                 for k in range(w*Da+1)] for i in range(w*Dm+1)]
        for row in center:
            for v in row:common=lcm(common,v.denominator)
        centers[j]=center

    mff=[local_values(w,lookup_m,m) for m in range(M)]
    integ={j:[[int(common*u) for u in row] for row in C] for j,C in centers.items()}
    bad=None
    rows=[]
    real=F(0)
    for m in range(2,M):
        j=m.bit_length()-1
        z=[sum(v*a for v,a in zip(mff[m],col)) for col in zip(*integ[j])]
        for a in range(m):
            value=point(j,m,a)
            assert F(sum(v*b for v,b in zip(z,aff[a])),common)==value
            real+=value
            rows.append((j,m,a))
            if m>=Dm and bad is None:
                # 故意少给共享变量 m 一次幂。有限训练范围 m<Dm 时难以发现。
                weights,wrong=compile_polynomial(lambda z:point(j,z,a),w,Dm-1)
                wrongvalue=sum(v*b for v,b in zip(weights,local_values(w,wrong,m)))
                if value!=wrongvalue:
                    bad=dict(m=m,a=a,j=j,degree_wrong=Dm-1,difference=str(value-wrongvalue))
    assert bad is not None
    # 每组一条常数项，实际目标为 Σ(1−P)。禁用时中心也乘同一分母。
    target=len(rows)-real
    signed=int(common*target)
    assert F(signed,common)==target
    zmax=max(abs(c) for u in integ.values() for line in u for c in line)
    size=len(rows)*(w*Dm+1)*(w*Da+1)
    bound=len(rows)*common+size*zmax*max(map(max,mff))*max(map(max,aff))
    assert abs(signed)<=bound
    mod,answer=1,0
    hits=0
    banned=0
    used=[]
    for p in primes(20000):
        residual={j:[[-a%p for a in row] for row in u] for j,u in integ.items()}
        value=len(rows)*(common%p)
        for j,m,a in rows:
            va=[v%p for v in aff[a]]
            vm=[v%p for v in mff[m]]
            # 局部整数先改写成非负代表。内部求和至此无除法，也未把中间和取模。
            value+=sum(loc*sum(x*y for x,y in zip(line,va))
                       for loc,line in zip(vm,residual[j]))
        precision=(len(rows)*p+size*p**3).bit_length()
        assert value<2**precision
        assert value%p==signed%p
        answer+=((value-answer)*pow(mod,-1,p)%p)*mod
        mod*=p
        used.append(p)
        hits=max(hits,precision)
        banned+=common%p==0
        if mod>2*bound:break
    assert mod>2*bound and banned>0
    if answer>mod//2:answer-=mod
    assert answer==signed
    return dict(T=T,width=w,rational_points=len(rows),degree=[Dm,Da],
        center_shape=[w-1,w*Dm+1,w*Da+1],one_power_short=bad,
        common_denominator_bits=common.bit_length(),largest_center_bits=zmax.bit_length(),
        signed_result_bits=abs(signed).bit_length(),predictable_upper_bits=bound.bit_length(),
        primes_used=len(used),largest_prime=used[-1],primes_dividing_denominator=banned,
        max_contraction_bits=hits,total_reconstruction_bits=mod.bit_length(),
        exact_result=str(target),after_crt=str(F(answer,common)))


if __name__=='__main__':
    print(json.dumps(dict(status='数值',refs=['OAI-D1','Ye','Ni'],audit=check()),
        ensure_ascii=False,indent=2))
