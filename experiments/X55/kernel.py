#!/usr/bin/env python3
"""X55 逐地址检验。复现 python3 -B kernel.py。见 ENGINE.md 与 readings.json。"""
from fractions import Fraction as F
from math import comb, factorial, gcd, prod, isqrt
from collections import Counter
from functools import lru_cache
import json


def primes(N):
    sieve = bytearray([1]) * (N+1)
    sieve[:2] = b'\0\0'
    for p in range(2, isqrt(N)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes(1+(N-p*p)//p)
    return [j for j,b in enumerate(sieve) if b]


def multiply(a,b):
    v = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j] += x*y
    return v


def transpose_lagrange(size, c):
    """已知权 sum_r c[r][t^r]，求在 0,...,size 的点值权。"""
    allroots=[1]
    for j in range(size+1):
        allroots=multiply(allroots,[-j,1])
    result=[]
    for j in range(size+1):
        Q=[0]*(size+1)
        for r in range(size,-1,-1):
            Q[r] = allroots[r+1] + (j*Q[r+1] if r<size else 0)
        assert multiply(Q,[-j,1])==allroots
        result.append(sum(a*b for a,b in zip(Q,c)) /
                      ((-1)**(size-j)*factorial(j)*factorial(size-j)))
    return result


def compile_polynomial(f,w,D):
    """将次数 <= D 的一元有理多项式编为一个共享索引和各位的局部表。"""
    row = [F(f(j)) for j in range(D+1)]
    delta=[]
    while row:
        delta.append(row[0])
        row=[b-a for a,b in zip(row,row[1:])]
    weights=transpose_lagrange(w*D, delta)
    tables=[[sum(comb(2**j,r)*t**r for r in range(D+1)) for j in range(w)]
            for t in range(w*D+1)]
    return weights,tables


def local_values(w,tables,x):
    return [prod(u for j,u in enumerate(row) if (x>>j)&1) for row in tables]


def poly_test():
    tested=0
    for w,D in [(1,0),(3,1),(4,5),(8,7),(9,12)]:
        def f(x):return sum(F((-2)**r * (x-4)**r, r+2) for r in range(D+1))
        weights,tables=compile_polynomial(f,w,D)
        for x in range(1<<w):
            assert sum(a*b for a,b in zip(weights,local_values(w,tables,x)))==f(x)
            tested+=1
    # 非可分二元多项式，其中交叉系数允许两个索引共用一张表
    def g(x,y):return (x*y-5)**3 - F(2*x*x+y*x+3,7)
    w,D=4,3
    maps=[compile_polynomial(lambda x,r=r:x**r,w,D) for r in range(D+1)]
    wx=[W for W,_ in maps]
    L=w*D+1
    M=[[sum(comb(3,r)*(-5)**(3-r)*wx[r][i]*wx[r][j] for r in range(4))
        -(2*wx[2][i]*wx[0][j]+wx[1][i]*wx[1][j]+3*wx[0][i]*wx[0][j])/7
        for j in range(L)] for i in range(L)]
    vals=[local_values(w,maps[0][1],x) for x in range(1<<w)]
    for x,a in enumerate(vals):
        for y,b in enumerate(vals):
            assert sum(a[i]*b[j]*M[i][j] for i in range(L) for j in range(L))==g(x,y)
    return dict(univariate=tested,bivariate=4**w,mixed_index_shape=[L,L])


def geometric(u,t):
    if u==1:
        return F(t+1)
    return (1-u**(t+1))/(1-u)


def atan_inv(q,t):
    return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(t))


def dyadic(x):
    j = x.bit_length()-1
    return j,F(x,2**j)


def round_dyadic(x,B):
    return F(round(x * (1<<B)),1<<B)


def prime_kernel(limit=70, depth=18):
    """仅测试逐点有理展开。用 Machin 近似 π，精度与误差据实记录。"""
    pi=16*atan_inv(5,depth)-4*atan_inv(239,depth)
    def log_series(u):
        return sum((-1)**(i-1)*u**i/i for i in range(1,depth+1))
    log2=2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(depth))
    log32=log_series(F(1,2))
    prec=80

    @lru_cache(None)
    def loga(x):
        if x==1:return F(0)
        j,y=dyadic(x)
        return j*log2+log32+log_series((2*y-3)/3)

    @lru_cache(None)
    def iloga(x):
        assert x>=2
        j=x.bit_length()-1
        mid=(j+1)*log2
        return geometric(1-loga(x)/mid,depth)/mid

    @lru_cache(None)
    def ram(d):
        j,z=dyadic(d)
        dinv=geometric(1-z/2,depth)/2
        total=0
        for a in range(d):
            if gcd(a,d)!=1:continue
            t=2*pi*F(a,2**j)*dinv
            c=1
            for i in range(depth,0,-1):
                c=1-c*t*t/((2*i)*(2*i-1))
            # 这里额外逐值舍入，用于数值冒烟检查，正文的算法只在总和舍入
            total+=round_dyadic(c,prec)
        return total

    def approx(m):
        if m<2:return F(0)
        return -ram(m)*round_dyadic(iloga(m),prec)*sum(
            ram(d)*round_dyadic(loga(m//d),prec) for d in range(1,m+1) if m%d==0)

    pset=set(primes(limit))
    vals=[approx(m) for m in range(limit+1)]
    maxerr,m=max((abs(v-int(m in pset)),m) for m,v in enumerate(vals))
    return dict(last=limit,order=depth,extra_round_bits=prec,indicators_wrong=[
        n for n,v in enumerate(vals) if round(v)!=int(n in pset)],
        max_absolute_error=float(maxerr),max_at=m,prefix_sum_error=float(sum(vals)-len(pset)),
        reflected_2toN_wrong=[N for N in range(4,limit+1,2) if round(sum(
            vals[n]*vals[N-n] for n in range(2,N)))!=sum(N-p in pset for p in pset)])


def factor_tables(limit, Y):
    """按列表 P 与严格递增表 D 生成候选 m=s*prod(P)，容斥验证 s。"""
    p=primes(limit)
    large=[q for q in p if q>Y]
    def generate(bound, first=0, strict=False):
        yield (),1
        for i in range(first,len(large)):
            q=large[i]
            if q>bound:break
            for seq,z in generate(bound//q,i+int(strict),strict):
                yield (q,)+seq,q*z
    smooth=[0]*(limit+1)
    wrong=[0]*(limit+1)
    for seq,d in generate(limit,strict=True):
        for m in range(d,limit+1,d):
            smooth[m]+=(-1)**len(seq)
    for seq,d in generate(limit,strict=False):
        for m in range(d,limit+1,d):
            wrong[m]+=(-1)**len(seq)
    accepted={}
    candidates=0
    for seq,prodseq in generate(limit):
        for s in range(1,limit//prodseq+1):
            candidates+=1
            if smooth[s]:
                assert smooth[s]==1 and s*prodseq not in accepted
                accepted[s*prodseq]=(seq,s)
    for m in range(1,limit+1):
        z=m
        factors=[]
        for q in large:
            if q>z:break
            while z%q==0:
                z//=q
                factors.append(q)
        assert accepted[m]==(tuple(factors),z)
    first=next(m for m in range(1,limit+1) if smooth[m]!=wrong[m])
    # 准确保留同一地址。错位对照把右端所有输出等量轮换一格
    pairs=[]
    for N in (142,930,4094,8190):
        if N-1>limit: continue
        shifted=[v+210 if v+210<N else (v-1)%210+1 for v in range(1,N)]
        assert sorted(shifted)==list(range(1,N)) and all((v-u)%210==0 for u,v in enumerate(shifted,1))
        hist=[]
        for delta in (0,1):
            c=Counter()
            for x in range(1,N):
                y=N-x
                if delta:
                    # 保持右端模 210 的全部标签和边际分布
                    y=y+210 if y+210<N else (y-1)%210+1
                L,s=accepted[x]
                R,t=accepted[y]
                c['large_prime_pair']+=int(s==t==1 and len(L)==len(R)==1)
                c['large_semi_pair']+=int(s==t==1 and len(L)==len(R)==2)
                c['smooth_pair']+=int(not L and not R)
                c['same_remainder']+=int(s==t)
            hist.append(dict(c))
        pairs.append(dict(N=N,exact=hist[0],rotate_in_mod210=hist[1]))
    return dict(limit=limit,Y=Y,candidates=candidates,accepted=len(accepted),
        first_if_repeating_inclusion_exclusion_allowed=[first,smooth[first],wrong[first]],
        paired=pairs)


def interval_test(X=40000,glist=(4,8,16,26)):
    all_p=primes(X+max(glist))
    p=set(all_p)
    reports=[]
    for g in glist:
        small=[q for q in all_p if q<=g]
        Q=prod(small)
        live={}
        gaps=nogb=0
        for m in range(g+1,X+1):
            h=m%Q
            if h not in live:
                live[h]=[j for j in range(g+1) if gcd(h+j,Q)==1]
            mask=live[h]
            good=(0 in mask and g in mask and m in p and m+g in p and
                  not any(m+j in p for j in mask if 0<j<g))
            assert good==(m in p and m+g in p and not any(m+j in p for j in range(1,g)))
            gaps+=good
            N=m+g
            if N%2==0 and N<=X:
                nomatch=not any(g-j in p and m+j in p for j in mask)
                assert nomatch==(not any(N-q in p for q in small))
                nogb+=nomatch
        reports.append(dict(X=X,g=g,primorial=Q,classes_visited=len(live),
            max_live_offsets=max(map(len,live.values())),gap_left_gt_g_le_X=gaps,
            no_small_goldbach_even_gt_2g_le_X=nogb))
    return reports


if __name__=='__main__':
    out=dict(origin="X55-engine",sources=["OAI-D1","Ni","Tul-notes","Ye"],status="数值",
             poly=poly_test(),
             small_order=prime_kernel(depth=3),
             larger_order=prime_kernel(),
             rough=[factor_tables(8192,t) for t in (4,17,31)],
             interval=interval_test())
    assert out['small_order']['indicators_wrong']
    assert out['larger_order']['indicators_wrong']==[]
    assert out['larger_order']['reflected_2toN_wrong']==[]
    print(json.dumps(out,ensure_ascii=False,indent=2))
