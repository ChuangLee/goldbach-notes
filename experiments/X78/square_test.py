#!/usr/bin/env python3
"""Selberg 平方、无穷卷积核误差、联合权极值和物理地址。"""
from fractions import Fraction as F
from math import factorial, log, prod, gcd, lgamma
from pathlib import Path
from random import Random
import json
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent/"X75"))
from cross_test import tables

# 前三组共七枚，其余组以均值代入。区间宽度按 1/48 计。
WIDTHS = [24,4,4,1,1,1,1]
TAIL_VAR = F(1,19200)


def numerator(widths):
    v=[1]
    for b in widths:
        v=v+[0]*b
        for i in range(len(v)-1,b-1,-1):
            v[i]-=v[i-b]
    return v


COEF=numerator(WIDTHS)


def absolute_gap():
    w=WIDTHS*2
    # E|V-V'| = 2 E(.75-V-V')_+，V 是前七项的归一化随机宽度。
    a=sum(c*max(0,36-j)**15 for j,c in enumerate(numerator(w)))
    return F(2*a,48*factorial(15)*prod(w))


GAP=absolute_gap()


def hinge(x):
    if x<=0:
        return 0.
    if x>0.375:
        return (x-.375)+hinge(.75-x)
    return sum(c*max(0.,48*x-i)**8 for i,c in enumerate(COEF) if i<48*x)/(48*factorial(8)*prod(WIDTHS))


def kernel(d,delta):
    d,delta=float(d),float(delta)
    def h(t):
        if t<=0:
            return 1.
        if t>=d+delta:
            return 0.
        if t>(d+delta)/2:
            return 1.-h(d+delta-t)
        if t>=delta:
            return 1.-(t-delta/2)/d
        return 1.-delta/d*hinge(t/delta-.125)
    return h


def energy(d,delta):
    assert d>delta
    c=1/d-delta*GAP/d**2
    cmin=c-4*delta*TAIL_VAR/d**2
    point_error=delta*TAIL_VAR/d
    assert 1/(d+delta)<=cmin<=c<=1/d
    return c,cmin,point_error


def constants(d,D,w):
    d,D,w=F(d),F(D),F(w)
    assert d+w<D
    h,hlo,err=energy(d,w)
    l,llo,err2=energy(D,w)
    # 在左侧过渡带 h' 与 l' 同比例。
    z=1/D-w*GAP/(2*d*D)
    zlo=z-2*w*TAIL_VAR/(d*D)
    C=2*h*l+l*l+2*z*z-4*l*z-2*h
    lower=2*hlo*llo+llo*llo+2*zlo*zlo-4*l*z-2*h
    upper=2*h*l+l*l+2*z*z-4*llo*zlo-2*hlo
    assert lower<=C<=upper
    assert lower>=8-F(4,289)
    hkernel=kernel(d,w)
    hm=max(abs(hkernel(t)+hkernel(float(d+w)-t)-1) for t in [i*float(d+w)/700 for i in range(701)])
    assert hm<1e-11
    return dict(d=str(d),D=str(D),w=str(w),gap_rational=str(GAP),
                max_error_h=float(err),max_error_l=float(err2),
                c_approx=float(h),c_exact=[float(hlo),float(h)],
                c_l_approx=float(l),mixed_inner=float(z),symmetry_residual=hm,
                shift_approx=float(h*(h-2)),shift_exact=[float(hlo*(hlo-2)),float(h*(h-2))],
                mixed_shift_approx=float(C),mixed_shift_exact=[float(lower),float(upper)])


def projected(extended,seed):
    rng=Random(seed)
    m,n=(33,34) if extended else (10,20)
    step=F(1,4*m)
    A=n*step
    M=[[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if extended:
                M[i][j]=(4*int(i<m)+4*int(j<m))/A-1/(A*A)
            elif i<m and j<m:
                M[i][j]=F(16)
    def cost(V):
        r=[step*sum(row) for row in V]
        c=[step*sum(row) for row in zip(*V)]
        return step**2*sum(x*x for row in V for x in row)-step*(sum(x*x for x in r)+sum(x*x for x in c))
    target=8-(4-1/A)**2 if extended else F(8)
    assert cost(M)==target
    smallest=None
    for z in range(20):
        G=[[F(0) for _ in range(n)] for _ in range(n)]
        for _ in range(35):
            if rng.randrange(2):
                i,j=rng.randrange(m),rng.randrange(m)
                G[i][j]+=1
                G[0][0]-=1
            else:
                i,j=rng.randrange(n),rng.randrange(n)
                if not extended and i+j+2>n:
                    continue
                G[i][j]+=1
                G[i][0]-=1
                G[0][j]-=1
                G[0][0]+=1
        V=[[x+y for x,y in zip(a,b)] for a,b in zip(M,G)]
        assert cost(V)-cost(M)==cost(G)>=0
        smallest=cost(G) if smallest is None else min(smallest,cost(G))
    return dict(extended=extended,n=n,m=m,seed=seed,sharp=str(target),min_perturbation=str(smallest))


def sieve_check(N,R=70):
    primes=(2,3,5,7,11,13)
    g={1:F(1)}
    B={1:F(1)}
    for p in primes:
        u=F(2-int(N%p==0),p)
        for d in list(g):
            g[p*d]=g[d]*u
            B[p*d]=B[d]*u/(1-u)
    G=sum(b for d,b in B.items() if d<=R)
    def mu(d):
        return (-1)**sum(d%p==0 for p in primes)
    lam={d:sum(mu(a//d)*mu(a)*B[a]/G for a in B if a<=R and a%d==0)/g[d] for d in B if d<=R}
    assert lam[1]==1
    expected=sum(u*v*g[d*e//gcd(d,e)] for d,u in lam.items() for e,v in lam.items())
    assert expected==1/G
    period=prod(primes)
    passed=0
    total=0
    den=prod(set(q.denominator for q in lam.values()))
    integers={d:int(u*den) for d,u in lam.items()}
    for x in range(period):
        b=gcd(period,x*(N-x))
        score=sum(u for d,u in integers.items() if b%d==0)
        passed+=b==1
        total+=score*score
    assert F(total,den*den*period)==expected>=F(passed,period)
    return dict(N=N,R=R,period=period,accepted=passed,average_square=str(expected))



def derivative_envelope(d=.19,w=.01):
    # D_k 是 (S3) 第一项，T_k 是 (S6) 的单纯形分母乘上反侧 4^k。
    # dyadic i=2^j,...,2^(j+1)-1 上 b_i 一致。
    out=[]
    for j in (0,1,2,4,8,16,24,32,40,48,56,64):
        k=1<<j
        neglog=sum((1<<r)*log((r+1)*(r+2)*(1<<r)) for r in range(j))
        D=(k-1)*log(2/w)-log(d)+neglog
        T=k*log(4)+2*D-lgamma(k+1)-lgamma(2*k)
        b=1/((j+1)*(j+2)*k)
        ratio=16/(w*w*b*b*(k+1)*(2*k)*(2*k+1))
        norm=T/k+log(k)-4*log(log(k+2))
        # 归一后的常量应有界，且沿大 k 的倍率趋向 0。
        assert norm < log(10**11)
        out.append(dict(j=j,k=str(k),log10_T_div_k=T/k/log(10),
                        T_next_over_T=ratio,log_of_normalized=norm))
    assert out[-1]['T_next_over_T']<1e-6
    return out


def real(N,cfg,K=7):
    d,D,w=map(float,map(F,(cfg['d'],cfg['D'],cfg['w'])))
    h,l=kernel(d,w),kernel(D,w)
    sp,mu,k,pp=tables(N)
    scale=2*log(N)**2/N
    for p in range(2,N+1):
        if sp[p]==p:
            scale/=p/(p-1) if N%p==0 else 1-1/(p-1)**2
    lo=(N+3)//4
    hi=3*N//4
    pairs=[(i,log(i)) for i in range(1,int(N**(D+w))+2) if mu[i]]
    hj=[0.]*(N+1)
    lj=[0.]*(N+1)
    witness=None
    for n in range(lo,hi+1):
        if not mu[n]:
            continue
        a=log(n)
        shortcut=0.
        for m,t in pairs:
            if t>(D+w)*a:
                break
            if n%m:
                continue
            r=h(t/a)
            hj[n]+=mu[m]*r
            lj[n]+=mu[m]*l(t/a)
            shortcut+=mu[m]*r*r
        if witness is None and abs(shortcut-hj[n]**2)>1e-6:
            witness=dict(x=n,k=k[n],W=hj[n]**2,square_inside=shortcut)
    rows=[]
    for mix in (False,True):
        def weight(x,y):
            if mix:
                return (hj[x]*lj[y]+lj[x]*hj[y]-lj[x]*lj[y])**2
            return (hj[x]*hj[y])**2
        total=prime1=prime2=shifted=0.
        count=[0.]*(K+2)
        countpp=shiftpp=0
        for x in range(lo,hi+1):
            y=N-x
            v=lo+(y+2-lo)%(hi-lo+1)
            pp1=k[x]==1
            pp2=k[y]==1
            countpp+=pp1 and pp2
            shiftpp+=pp1 and k[v]==1
            W=weight(x,y)
            if pp1:
                assert abs(W-hj[y]**2)<1e-10
            if pp1 and pp2:
                assert W==1
            total+=W
            prime1+=W*pp1
            prime2+=W*pp2
            if min(k[x],k[y])>=2:
                count[min(K+1,max(k[x],k[y]))]+=W
            if min(k[x],k[v])>=2:
                shifted+=weight(x,v)
        c=cfg['mixed_shift_approx'] if mix else cfg['shift_approx']
        exact_difference=total-prime1-prime2
        assert abs(sum(count)-exact_difference-countpp)<1e-6
        finite=[]
        for t in range(2,K+1):
            q=sum(count[2:t+1])*scale
            discarded=sum(count[t+1:])*scale
            identity=q-exact_difference*scale-countpp*scale
            assert discarded>=0 and abs(identity+discarded)<1e-7
            finite.append(dict(K=t,Q=q,discarded=discarded,algebra_residual=identity,
                               with_asymptotic_constant=q-c))
        rows.append(dict(mixed=mix,total=total*scale,PW=prime1*scale,WP=prime2*scale,
                         actual_subtraction=exact_difference*scale,asymptotic_target=c,
                         shifted_Q=shifted*scale,cutoffs=finite))
    return dict(N=N,lo=lo,hi=hi,prime_pairs=countpp,shifted_prime_pairs=shiftpp,gN=countpp*scale,
                shortcut=witness,tests=rows)


if __name__=='__main__':
    smooth=constants('19/100','49/200','1/100')
    near=constants(F(1,4)-F(1,500000),F(17,66)-F(1,500000),'1/1000000')
    assert near['mixed_shift_exact'][1]<8
    payload=dict(smooth=smooth,near=near,derivative=derivative_envelope(),projected=[projected(False,671),projected(True,672)],
                 sieve=[sieve_check(n) for n in (120,128,182,210)],
                 real=[real(n,smooth) for n in (8192,65536,200002,294912,600006)])
    Path('square_test.json').write_text(json.dumps(payload,indent=2)+'\n')
    print(near)
    for row in payload['real']:
        print(row['N'],row['gN'],row['shortcut'],[(r['mixed'],r['actual_subtraction'],
                r['cutoffs'][0]['discarded'],r['cutoffs'][1]['discarded']) for r in row['tests']])
