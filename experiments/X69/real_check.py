"""真整数表压力测试。参数是小规模可见的代入值，与渐近的 L^{-ε} 分开。"""
from array import array
from collections import defaultdict
from math import gcd,isqrt,log
from pathlib import Path
import json
import argparse

BASE=(262144,720720,1048576)
HOLDOUT=(1114102,1500058)
POWER=(6,7)  # 固定分母 8
PARITY=('ee','eo','oe','oo')


def table(Y):
    lpf=array('I',[0])*(Y+1)
    for p in range(2,Y+1):
        if not lpf[p]:
            for v in range(p,Y+1,p):
                lpf[v]=p
    parity=bytearray(Y+1)
    for n in range(2,Y+1):
        parity[n]=1-parity[n//lpf[n]]
    return lpf,parity


def root8(N):
    a=0
    b=1<<((N.bit_length()+7)//8)
    while b-a>1:
        m=(a+b)//2
        if m**8<=N:a=m
        else:b=m
    return a


def rough_masks(N,P,limit,lpf):
    # D=(7/4) N^(1-P/8)，错位检验只取 N^(1-P/8) 作上界。
    hi=root8(N**3)
    lo=root8(N**(8-P))
    lo_correct=root8(7**8*N**(8-P)//4**8)
    E=bytearray([1])*(limit+1)
    wrong=bytearray([1])*(limit+1)
    cnt=0
    for p in range(lo+1,hi+1):
        if lpf[p]!=p or N%p==0:continue
        if p>lo_correct:cnt+=1
        for n in range(p,limit+1,p):
            wrong[n]=0
            if p>lo_correct:
                E[n]=0
    return E,wrong,[lo,lo_correct,hi,cnt]


def pairs(N,P,lpf,parity):
    M=N*120
    limit=7*N//4
    p0=root8(N**P)
    E,wrong,settings=rough_masks(N,P,limit,lpf)
    G=bytearray(int(x>p0) for x in lpf[:limit+1])
    first_miss=None
    total=0
    for n in range(1,limit+1):
        if not G[n]:continue
        assert E[n]
        total+=1
        if not wrong[n] and first_miss is None:
            first_miss={'n':n,'p':lpf[n],'a':n//lpf[n]}
    projected=defaultdict(lambda:[0,0])
    for n in range(1,N+1):
        group=projected[gcd(n,M)]
        group[0]+=1
        group[1]+=G[n]
    m={q:v[1]/v[0] for q,v in projected.items()}
    out=[]
    for sign in (-1,1):
        n0=N//4+1
        n1=(3*N-1)//4
        count=n1-n0+1
        denom=joint=primes=pairsprime1=primeplus=left=right=0
        qmid=0.
        remainders=[0]*4
        bygroup=defaultdict(lambda:[0,0,0,0,0,0,0])
        witness=None
        imax=[0,0]
        for n in range(n0,n1+1):
            y=N+sign*n
            a,b=G[n],G[y]
            pr=int(lpf[n]==n)
            qr=int(lpf[y]==y)
            left+=a
            right+=b
            joint+=a*b
            primes+=pr*qr
            pairsprime1+=pr
            primeplus+=pr*b
            denom+=E[n]*E[y]
            d1,d2=gcd(n,M),gcd(y,M)
            qmid+=m.get(d1,0)*m.get(d2,0)
            # 每个联合公因子分组内把第二列循环左移一位。
            h=bygroup[d1,d2]
            if not h[0]:
                h[4]=b
                h[6]=qr
            else:
                h[1]+=h[3]*b
                h[2]+=h[5]*qr
            h[0]+=1
            h[3]=a
            h[5]=pr
            if a*b:
                x=n//lpf[n]
                z=y//lpf[y]
                i=2*parity[x]+parity[z]
                remainders[i]+=1
                imax[0]=max(imax[0],x)
                imax[1]=max(imax[1],z)
                if witness is None:
                    witness=dict(n=n,y=y,a=x,b=z,p=lpf[n],q=lpf[y])
        rotG=sum(h[1]+h[3]*h[4] for h in bygroup.values())
        rotP=sum(h[2]+h[5]*h[6] for h in bygroup.values())
        assert sum(remainders)==joint
        assert joint<=denom
        out.append(dict(sign=sign,interval=[n0,n1],rows=count,
             group_count=len(bygroup),left=left,right=right,both=joint,rough_pairs=denom,
             independent_same_marginals=round(left*right/count,4),
             exact_gcd_projection=round(qmid,4),rotated_inside_gcd_pair=rotG,
             cofactor_parity=dict(zip(PARITY,remainders)),max_cofactors=imax,
             real_prime_pairs=primes,rotated_prime_pairs=rotP,first_prime=pairsprime1,
             prime_and_giant=primeplus,first_witness=witness))
    return dict(N=N,alpha=P/8,threshold_integer=p0,far_sieve_integer_cutoffs=settings,
           input_role='base' if N in BASE else 'holdout',
           all_inclusion_checks=total,missing_if_cutoff_too_small=first_miss,
           rows_by_sign=out)


def main():
    ar=argparse.ArgumentParser()
    ar.add_argument('--more',type=int,nargs='*',default=[])
    ar.add_argument('--out',default='real_check.json')
    args=ar.parse_args()
    centers=BASE+HOLDOUT+tuple(args.more)
    lpf,parity=table(7*max(centers)//4)
    cases=[pairs(N,P,lpf,parity) for N in centers for P in POWER]
    assert any(c['missing_if_cutoff_too_small'] is not None for c in cases)
    assert all(x['rows']>0 for c in cases for x in c['rows_by_sign'])
    obj={'status':'ok','strict_inner_window':'N/4 < n < 3N/4',
         'projection_modulus':'120 N',
         'far_sieve_test':'((7/4)*N^(1-alpha),N^(3/8)] excluding divisors of N',
         'negative':'lower cutoff N^(1-alpha) without the 7/4 margin',
         'centers_base':BASE,'centers_holdout':HOLDOUT,'cases':cases}
    Path(args.out).write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
    for c in cases:
        for x in c['rows_by_sign']:
            print(c['N'],c['alpha'],x['sign'],x['rows'],x['both'],x['rotated_inside_gcd_pair'],
                       x['exact_gcd_projection'],x['real_prime_pairs'],x['rotated_prime_pairs'])


if __name__=='__main__':main()
