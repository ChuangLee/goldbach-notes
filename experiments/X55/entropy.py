#!/usr/bin/env python3
"""X55 完整幂表实验。精确门限采用整数比较。机器输出见 entropy.json。"""
from math import isqrt,log,exp,pi,sqrt,prod,fsum
from heapq import heapify,heappop,heappush
from array import array
from collections import Counter
from functools import lru_cache
import json


def least_factors(X):
    g=array("I",[0])*(X+1)
    for p in range(2,isqrt(X)+1):
        if g[p]:continue
        for k in range(p*p,X+1,p):
            if not g[k]:g[k]=p
    return g


def factor(x,g):
    out=[]
    while x>1:
        p=g[x] or x
        a,q=0,1
        while x%p==0:
            x//=p
            q*=p
            a+=1
        out.append((q.bit_length(),a))
    return tuple(out)


def tree(widths):
    d=list(widths)
    heapify(d)
    total=0
    while len(d)>1:
        e=heappop(d)+heappop(d)
        total+=e
        heappush(d,e)
    return total


def census(n):
    X=(1<<n)-1
    g=least_factors(X)
    keys=(2,3,4,5)
    powers=[k**n for k in keys]
    @lru_cache(None)
    def inspect_shape(f):
        widths=tuple(u for u,e in f)
        z=sum(widths)
        assert z<=n+len(f) and sum(e for u,e in f)<=n
        p=n**z
        q=prod(w**w for w in widths)
        masks=sum(1<<i for i,M in enumerate(powers) if p<=M*q)
        cost=tree(widths)
        ent=log(p/q)
        if z:
            floorcost=(ent+z*log(z/n))/log(2)
            assert floorcost-1e-7<=cost<=floorcost+z+1e-7
        prime=len(f)==1 and f[0][1]==1
        if prime:assert masks==(1<<len(keys))-1
        return masks,cost,ent/n,prime

    codes={}
    occurrences=Counter()
    class_data=[]
    lab=array("I",[0])
    wrong=None
    for m in range(1,X+1):
        f=factor(m,g)
        if f not in codes:
            codes[f]=len(codes)
            class_data.append(inspect_shape(f))
        j=codes[f]
        lab.append(j)
        occurrences[j]+=1
        if wrong is None and any(e>1 for _,e in f):
            u=m
            ws=[]
            while u>1:
                p=g[u] or u
                ws.append(p.bit_length())
                u//=p
            wrong_keep=n**sum(ws)<=powers[0]*prod(w**w for w in ws)
            accepted=bool(class_data[j][0]&1)
            if accepted!=wrong_keep:
                wrong=dict(m=m,collapsed=f,expanded=ws,actual=accepted,wrong=wrong_keep)
    assert sum(occurrences.values())==X
    if n<=12:
        # 完全独立地生成另一份表，检查有序幂、唯一性和全部地址。
        p=[q for q in range(2,X+1) if not g[q]]
        visited=set()
        def generate(start,value,f):
            assert value not in visited and lab[value]==codes[f]
            visited.add(value)
            for k in range(start,len(p)):
                if value*p[k]>X:break
                q,a=p[k],1
                while q*value<=X:
                    generate(k+1,q*value,f+((q.bit_length(),a),))
                    q*=p[k]
                    a+=1
        generate(0,1,())
        assert len(visited)==X
    counts=[]
    for i,k in enumerate(keys):
        keep=sum(v for j,v in occurrences.items() if class_data[j][0]&(1<<i))
        counts.append(dict(K=k,keep=keep,omitted=X-keep,
            possible_shapes=sum(bool(x[0]&(1<<i)) for x in class_data)))
    paired=[]
    for N in (X-1,3*(1<<(n-1))+2):
        lo=max(1,N-X)
        hi=min(X,N-1)
        length=hi-lo+1
        variants=[]
        for rot in (0,1):
            seen=Counter()
            one_end=Counter()
            for x in range(lo,hi+1):
                y=N-x
                if rot:
                    y=y+210 if y+210<=hi else lo+(y-lo)%210
                    assert lo<=y<=hi and (x+y-N)%210==0
                seen[lab[x],lab[y]]+=1
                one_end[lab[y]]+=1
            if rot:assert one_end==original
            else:original=one_end
            prime=kept=both=retained=0
            assert sum(seen.values())==length
            for (i,j),v in seen.items():
                maski,_,_,p=class_data[i]
                maskj,_,_,q=class_data[j]
                prime+=v*(p and q)
                if maski&maskj&1:
                    kept+=v
                    both+=1
                    retained+=v*(p and q)
            assert prime==retained and length-kept<=2*counts[0]["omitted"]
            variants.append(dict(rotated=rot,prime_pair=prime,K2_addresses=kept,
                                 K2_pair_cells=both,all_cells=len(seen)))
        paired.append(dict(N=N,addresses=length,tests=variants))
    return dict(n=n,rows=X,different_shapes=len(codes),first_if_expanded=wrong,limits=counts,
        mean_H=sum(v*class_data[j][2] for j,v in occurrences.items())/X,
        peak_H=max(row[2] for row in class_data),
        mean_tree_cost_over_n=sum(v*class_data[j][1] for j,v in occurrences.items())/(X*n),
        largest_tree_cost=max(row[1] for row in class_data),paired=paired)


def saddle(logK,steps=20000):
    # 只核连续积分部分。避免通过 exp(theta) 后再除掉同一因子。
    t=logK+.5*log(logK/(2*pi))
    def f(x):return exp(t*(x*(1-log(x))-1))
    def integral(h):
        return fsum((1 if j==0 or j==steps else 2 if j%2==0 else 4)*h(.5+j/steps)
                    for j in range(steps+1))/(3*steps)
    Z=integral(lambda x:f(x)/x)
    A=integral(lambda x:f(x)*log(x))
    boundary=(f(.5)-f(1.5))/t
    assert abs(A-boundary)<1e-11
    return dict(log_K=logK,theta=t,integral_Z_over_K=Z*sqrt(logK/(2*pi)),
                mean_s_log_s=boundary/Z,difference=abs(A-boundary))


if __name__=='__main__':
    print(json.dumps(dict(status='数值',refs=['Mertens','Tul-parity','Ye-power'],
        fixed_inputs=[census(n) for n in (12,16,19,21)],
        saddle_continuous=[saddle(u) for u in (4,16,64,256,1024)]),indent=2,ensure_ascii=False))
