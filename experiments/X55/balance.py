#!/usr/bin/env python3
"""在不读大端标签时固定余数表和候选，再做逐地址检验。见 ADAPTIVE.md §7。"""
from collections import Counter
from math import gcd,isqrt
import json
from adaptive import sieve


def first_prime(start):
    for x in range(start,2*start+1):
        if not any(x%d==0 for d in range(2,isqrt(x)+1)):return x
    raise AssertionError(start)


def pick(Q,T,y,n):
    # 小规模直接物化 C_r 节约实验时间。正文的多项式空间算法逐项重算。
    U=[c for c in range(Q) if gcd(Q,c)==1]
    F=len(U)
    C={r:[c for c in U if gcd(Q,r-c)==1] for r in range(0,Q,2)}
    P=first_prime(Q**3+1)
    worst=Q//2+1
    def loss(values):
        s=Counter(values)
        return sum((F*s[c]-Q//2)**2 for c in U)

    first=loss(C[r][0] for r in C)
    for i in range(P**2):
        # 遍历每个可能的 (a,b)，以固定步幅从给定一对起步
        a=(i*6364136223846793005+1234567891237)%P
        b=((i//P)*982451653+987654321119)%P
        assert gcd(6364136223846793005*982451653,P)==1
        choices={r:L[((a*r+b)%P)%len(L)] for r,L in C.items()}
        E=loss(choices.values())
        if E<=worst*F*F:break
    else:raise AssertionError('no seed')
    aux=first_prime(T+y+1)
    menus={}
    for r,c in choices.items():
        data=[]
        for k in range(1,T+1):
            u=(r-c)%Q
            z=u+(((k-u)*pow(Q,-1,aux))%aux)*Q
            for p in range(z,2**(n-1)+1,Q*aux):
                if p>=2 and not any(p%d==0 for d in range(2,isqrt(p)+1)):
                    data.append(p)
                    assert p%aux==k and (r-p)%Q==c
                    break
        assert len(set(data))==T
        menus[r]=data
    return menus,dict(P=P,phi=F,arithmetic_aux=aux,seed=[a,b],attempts=i+1,
        minimal_choice_square_loss=first/(F*F),new_square_loss=E/(F*F),threshold=worst,
        max_p=max(max(t) for t in menus.values()), distinct_targets=len(set(choices.values())))


def run(n,Q,y,T):
    X=2**n
    menus,r=pick(Q,T,y,n)
    # 选择到此结束，再读所有真实的大端素性
    v=sieve(2*X)
    totals=[0]*(T+1)
    mean0=hit0=0
    cutoff=2*X-r['max_p']
    for N in range(X,2*X,2):
        qs=[N-p for p in menus[N%Q]]
        totals[sum(v[q] for q in qs)]+=1
        mean0+=sum(v[q] and X<=q<cutoff for q in qs)
        hit0+=v[qs[0]]
    count=sum(v[X:cutoff])
    assert sum(totals)==X//2
    r.update(n=n,Q=Q,queries=T,all_inputs=X//2,hit_histogram=totals,
        one_hit=hit0,any_hit=X//2-totals[0],raw_restricted=mean0,
        uniform_reference=T*count*Q/(2*r['phi']),
        ratio=mean0*2*r['phi']/(T*count*Q))
    return r


if __name__=='__main__':
    print(json.dumps(dict(status='数值',refs=['Selberg','Tul-AP','Mertens'],
        tests=[run(n,Q,y,4) for n,Q,y in [(15,30,5),(18,210,7),(21,2310,11)]]),
        indent=2,ensure_ascii=False))
