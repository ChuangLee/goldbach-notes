"""数值核对 ROOT、COMPACT、GIANT、END 的有限等式和幂预算。仅用标准库。"""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import log,exp,gcd,prod,ceil,isqrt,factorial
from pathlib import Path
import json


def budget():
    delta=.005
    lower=.004
    upper=.005
    tt=.04
    h=(1-log(2))/2+delta*log(2)
    tilt=max(-delta**2+(exp(sign*delta)-1-sign*delta)/2 for sign in (-1,1))
    k=1000
    gam=1e-7
    eps=1e-11
    vals={
        "candidate_full_B_exponent":-1+6*h,
        "tilted_total_B_exponent":tilt,
        "trace_order":2*k,
        "trace_CRT_modulus_N_exponent":4*k*gam,
        "trace_oversize_N_exponent":8*k*gam,
        "record_power":2*tt+4*upper,
        "record_tail_power":.6,
        "second_representation_power":4*upper-tt,
        "trace_after_root_L_power":tt/(2*k)-lower*.02,
        "degree_removal_L_power":-lower*.01,
        "fine_kernel_sampling_L_power":upper-tt/2,
        "integrable_tail_C4_power":1-1.6*log(2),
        "total_cutoff_L_budget_relative":-lower*.00001+2*eps,
        "main_terminal_budget_relative":2*12*eps-.003+2*eps,
        "far_band_nonempty_requires_loglogN_over":log(2/gam)/eps}
    assert vals['candidate_full_B_exponent']<-.05
    assert tilt<-.00001
    assert vals['record_power']<.12
    assert vals['trace_oversize_N_exponent']<.5
    assert vals['trace_after_root_L_power']<-.00003
    assert vals['degree_removal_L_power']<-.00003
    for i in ['second_representation_power','fine_kernel_sampling_L_power',
              'integrable_tail_C4_power','total_cutoff_L_budget_relative',
              'main_terminal_budget_relative']:
        assert vals[i]<0
    return vals


def finite_crt():
    # 两轮小记录决定三个大根，整段恰为一个周期。
    P=(17,19,23)
    d=prod(P)
    cap=60*d
    def rec(n):
        a=n%5
        b=(n%3==(a+1)%3)
        c=n%4 if a==2 else -1
        return a,b,c
    def data(s):
        a,b,c=s
        r=a+3*int(b)+c
        return 2+a+int(b), r
    weight_sum=sum(data(rec(n))[0] for n in range(60))
    seen=Counter()
    for n in range(cap):
        h,r=data(rec(n))
        hits=[gcd(n-r-j,d)==1 for j in range(3)]
        seen['s1']+=h*hits[0]
        seen['s2']+=h*hits[0]*hits[1]
        seen['s3']+=h*hits[0]*hits[1]*hits[2]
    theo={}
    for j in range(1,4):
        theo[j]=prod(F(p-j,p) for p in P)
        assert F(seen['s%d'%j],d*weight_sum)==theo[j]
    assert theo[2]!=theo[1]**2
    return dict(period=cap,low_records=len({rec(n) for n in range(60)}),
        survival={str(j):str(theo[j]) for j in theo},
        actual_distinct_cov=str(theo[2]-theo[1]**2),
        repeated_root_cov=str(theo[1]-theo[1]**2),
        incorrect_independent_cov="0")


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def collision():
    # 真实整数 u∈[1,Q]，两个不同表示共用完全相同的有理根。
    for T in range(13,40):
        for c in range(T+1,3*T):
            if not prime(c):continue
            for b0 in range(T*c+1,2*T*c):
                b1=b0+6*c
                b2=b1+6*c
                V=b0*b1*b2
                if b2>=2*T*c or not all(prime(x) for x in [b0,b1,b2]):continue
                for Q in range(10*V,10*V+200,2):
                    if gcd(Q,c*V)!=1:continue
                    for l in range((b0-c)*Q//V+1,b0*Q//V+1):
                        if (b0*Q-V*l)%c:continue
                        u=(b0*Q-V*l)//c
                        assert 0<u<=Q
                        m1=b2*l
                        m2=b0*l
                        assert c*u==b0*(Q-b1*m1)
                        assert c*(u+6*Q)==b1*(Q-b2*m2)
                        assert c*(u+12*Q)==b2*(Q-b1*m2)
                        assert F(b0,c)==F(b1,c)-6
                        assert gcd(m1,m2)==l
                        p=next((p for p in range(b2+1,2*b2) if prime(p) and l%p==0 and Q%p),None)
                        if p is None:continue
                        return dict(T=T,Q=Q,u=u,c=c,b0=b0,b1=b1,b2=b2,
                            common_root=str(Q*F(b0,c)),common_factor=l,prime_witness=p,m1=m1,m2=m2)
    raise AssertionError('No repeated root')


def closed_walks():
    # 3 个位置和 4 条无序边，每条激活概率 1/3，其中两条平行。
    edges=[(0,1),(1,2),(0,2),(0,1)]
    def mult(X,Y):
        return [[sum(X[i][k]*Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    def trace6(X):
        C=mult(mult(X,X),X)
        return sum(sum(t*t for t in row) for row in C)
    direct=F()
    for sel in product([0,1],repeat=4):
        W=[[0]*3 for _ in range(3)]
        for bit,(a,b) in zip(sel,edges):
            W[a][b]+=3*bit-1
            W[b][a]+=3*bit-1
        direct+=F(trace6(W)*2**(4-sum(sel)),3**4)
    model=F()
    hist=Counter()
    for start in range(3):
        for seq in product(range(4),repeat=6):
            u=start
            for i in seq:
                a,b=edges[i]
                if u!=a and u!=b:break
                u=a+b-u
            else:
                if u!=start:continue
                powers=Counter(seq)
                w=prod(F(2**q+2*(-1)**q,3) for q in powers.values())
                if 1 in powers.values():
                    assert w==0
                    hist['singleton']+=1
                else:
                    assert len(powers)<=3
                    hist['no_singleton']+=1
                model+=w
    assert model==direct
    return dict(edges=edges,counts=hist,trace_centered_times_3=str(model))


def main():
    out={'status':'ok','power_budget':budget(),'adaptive_residues':finite_crt(),
         'integer_collision':collision(),'closed_walks':closed_walks()}
    text=json.dumps(out,sort_keys=True,indent=2)+'\n'
    Path(__file__).with_suffix('.json').write_text(text)
    print(text,end='')


if __name__=='__main__':main()
