"""[B] X51. Exact finite full-flip cutoff certificates for all J >= 6*lambda.

python3 -B experiments/X51/reviews/limit-review.py --check
Default builds certificates (NumPy only for finding candidates).
All verification below uses just integer arithmetic and the standard library.
"""
import argparse
import json
import math
from functools import lru_cache
from pathlib import Path

def rootfind(lam,k,L):
    # Guided search. Neither this initial density nor pivot arithmetic enters
    # the proof. The two adjacent degrees are certified independently below.
    import numpy as np
    grid=np.arange(L+1)
    ds=np.log(np.maximum(1,grid))
    LH=np.cumsum(math.log(lam)-ds)-math.log(lam)
    LH[0]=-np.inf
    weight=LH+ds
    phase=np.arccos(np.clip((grid-k)/(2*lam),-1.,1.))/np.pi
    roots=np.sort(L-np.searchsorted(phase[::-1].cumsum(),np.arange(k)+0.5))
    assert len(set(roots.tolist()))==k and min(roots)>0
    absent=np.ones(L+1,dtype=bool)
    absent[roots]=False
    def add(r):return ds[np.abs(grid-r)]
    for r in roots:weight += add(r)
    piv=0
    cycles=0
    while True:
        c=0
        for i,r in enumerate(roots):
            work=weight-add(r)
            work[~absent]=-np.inf
            work[r]=weight[r]
            m=np.max(work)
            a=np.exp(work-m)
            sm=a.cumsum()
            z=sm[-1]/2
            if sm[r-1] < z+1.e-9 and sm[r]>z-1.e-9:continue
            j=sm.searchsorted(z)
            assert absent[j] and j!=0
            absent[j]=False
            absent[r]=True
            roots[i]=j
            weight+=add(j)-add(r)
            piv+=1
            c+=1
        cycles+=1
        if c==0:break
        if cycles>100:raise ArithmeticError((cycles,piv))
    err=np.exp((weight-ds)[absent]-ds[roots].sum()).sum()
    return roots.tolist(),float(err)


# All logarithms are enclosed without floating-point calls. For n=2^m*y,
# 1<=y<2, t=(y-1)/(y+1)<=1/3, log y = 2*sum t^(2j+1)/(2j+1).
# Remainder after 20 terms <= 2/(3^41*41*(1-1/9)).
D=1<<48
S=1<<90
M=1<<46
Q=1<<112
assert 21*D*(20*41*8*3**41 + 18*S)<S*41*8*3**41

def series(a,b):
    return sum((2*S*a**i)//(i*b**i) for i in range(1,41,2))

LOG2=series(1,3)

@lru_cache(None)
def ilog(n):
    # Return p with p <= D log(n) <= p+2.
    m=n.bit_length()-1
    assert 0<=m<=20
    y=1<<m
    return (D*(m*LOG2+series(n-y,n+y)))//S


def enclosed(lo,hi):
    # Return integer bounds for Q exp(x), where lo <= D*x <= hi.
    # For |v|<=1/2, 1+v <= exp(v) <= 1+v+v^2. Use v=x/M,
    # then 46 outward-rounded squarings.
    U=D*M
    assert -U//2<=lo<=hi<=U//2
    a=Q+(Q*lo)//U
    b=Q-(((-hi*U-hi*hi)*Q)//(U*U))
    for _ in range(46):
        a=(a*a)//Q
        b=-((-b*b)//Q)
    return a,b


def certify(lam,k,code):
    # p(j)=product_{r in R} (1-j/r), R encodes the roots in binary.
    L=6*lam
    roots=[r for r in range(1,L+1) if (code>>r)&1]
    assert len(roots)==k and sum(1<<r for r in roots)==code
    rootset=set(roots)
    points=[j for j in range(1,L+1) if j not in rootset]
    logs=[0]+[ilog(j) for j in range(1,L+1)]
    norm=sum(logs[r] for r in roots)
    # V_j=j*h_j*product_{r!=j}|r-j|/product_{r in R}r.
    # V_j/j=h_j*|p(j)| off R. At root r the absolute derivative
    # condition in the basis j*product_{t!=r}(t-j) is
    # |sum_{j notin R} V_j/(r-j)| <= V_r.
    lower=[0]*(L+1)
    upper=[0]*(L+1)
    factorial=0
    for j in range(1,L+1):
        factorial+=logs[j]
        z=logs[j]+j*logs[lam]-factorial-norm
        z+=sum(logs[abs(r-j)] for r in roots)
        lower[j],upper[j]=enclosed(z-2*(j+k),z+2*(j+k+1))
    # Directed division and rounding. At most one unit per term is
    # lost when bounding a ceiling by floor+1.
    loss_min=sum(lower[j]//j for j in points)
    loss_max=sum(upper[j]//j for j in points)+len(points)
    worst=0
    for r in roots:
        lo=sum((lower[j] if j<r else upper[j])//(r-j) for j in points)
        hi=sum((upper[j] if j<r else lower[j])//(r-j) for j in points)+len(points)
        norm=max(abs(lo),abs(hi))
        assert norm<=lower[r], (lam,k,r,norm,lower[r])
        worst=max(worst,-((-10**9*norm)//lower[r]))
    # Outside 1..L, |p(j)|<=binomial(j-1,k)<=2^j. Geometric tail.
    tail=-((-Q*(2*lam)**(L+1)*(L+2))//(math.factorial(L+1)*(L+2-2*lam)))
    return dict(k=k,root_mask=hex(code),loss_lower=loss_min,
                loss_upper=loss_max+tail,max_gradient_ppb=worst,
                tail_upper=tail)

def build():
    rows=[]
    for lam in (8,16,32,64,128,256,512,1024,2048):
        # A starting point for the search only. Exact inequalities determine
        # both the last degree with full flip and its successor.
        k=2*lam-math.ceil(0.72*lam**(1/3)+0.87)
        guesses={}
        def solve(d):
            if d not in guesses:
                roots,err=rootfind(lam,d,6*lam)
                guesses[d]=(sum(1<<r for r in roots),err)
            return guesses[d]
        while solve(k)[1]<1:
            k-=1
        while solve(k+1)[1]>=1:
            k+=1
        good=certify(lam,k,solve(k)[0])
        next_degree=certify(lam,k+1,solve(k+1)[0])
        assert good['loss_lower']>=Q>next_degree['loss_upper']
        rows.append(dict(lam=lam,cutoff=k,last=good,after=next_degree))
    return dict(work='X51',grade='数值',description='各整数 λ 的精确满翻最大阶数，适用于所有 J≥6λ，含无穷。loss_lower 和 loss_upper 分别是 E_{k,J} 的下界和上界乘 denominator 后的有向整数界。每个根集以位掩码记录，第 r 位为 1 表示正格 r 是根。max_gradient_ppb 是 6λ 阶格表的根方向导数绝对值与根容量之比的十亿分上界。',denominator=Q,rows=rows)


def check():
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    assert data['denominator']==Q
    assert [a['lam'] for a in data['rows']]==[8,16,32,64,128,256,512,1024,2048]
    for a in data['rows']:
        lam=a['lam']
        k=a['cutoff']
        assert certify(lam,k,int(a['last']['root_mask'],16))==a['last']
        assert certify(lam,k+1,int(a['after']['root_mask'],16))==a['after']
        assert a['last']['loss_lower']>=Q>a['after']['loss_upper']
        print('certified',lam,k,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    if args.check:
        check()
    else:
        print(json.dumps(build(),sort_keys=True,indent=2,ensure_ascii=False))

