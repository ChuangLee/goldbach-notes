"""After the blind freeze. Recheck full X50 windows with exact rational log intervals."""
from math import prod,isqrt
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from collections import Counter
from pathlib import Path
import json,sys

DATA=[
    (262144,[68449,65581,65579,66821],[65657,65599,68227,67709]),
    (1048578,[307523,262193,262261,262511],[285667,262723,270323,262387]),
    (1048578,[307339,315127],[271181,349241]),
]

def factors(x):
    z=x
    a=[]
    for j in range(2,isqrt(x)+1):
        if j*j>z:
            break
        while z%j==0:
            a.append(j)
            z//=j
    if z>1:
        a.append(z)
    assert prod(a)==x
    return a

def logsmall(v,m=20):
    # For 1<=v<=2 the atanh parameter is at most 1/3.
    t=(v-1)/(v+1)
    assert 0<=t<=Q(1,3)
    lo=sum(2*t**(2*i+1)/(2*i+1) for i in range(m))
    return lo,lo+2*t**(2*m+1)/(2*m+1)/(1-t*t)

@lru_cache(None)
def lg(z):
    k=z.bit_length()-1
    l,u=logsmall(Q(z,2**k))
    a,b=logsmall(Q(2))
    return l+k*a,u+k*b

def ratio(q,n):
    a,b=lg(q)
    c,d=lg(n)
    return a/d,b/c

def interval(lo,hi,S=10**12):
    return [lo*S//1,-(-hi*S//1)]

def run(N,A,B):
    assert len(A)==len(B) and len(set(A+B))==len(A+B)
    rows={}
    for p in A+B:
        n=N-p
        f=factors(n)
        assert 4*p>N and 3*p<=N and factors(p)==[p] and len(f)==len(set(f))
        rows[p]=f
    tally={}
    for kind in ('fixed_N','actual_n'):
        hist=[Counter(),Counter()]
        side={'left':[Q(0),Q(0)],'right':[Q(0),Q(0)]}
        for j,bag in enumerate((A,B)):
            for p in bag:
                n=N-p
                r=rows[p]
                scale=N if kind=='fixed_N' else n
                q=r[0]
                a,b=ratio(q,scale)
                # All tested minima have x < 1/2. Left means x < (1-1/sqrt(2))/2.
                assert 2*b<1
                if 2*(1-2*b)**2>1:
                    s=side['left']
                else:
                    assert 2*(1-2*a)**2<1
                    s=side['right']
                for k in range(len(r)+1):
                    for D in combinations(r,k):
                        d=prod(D)
                        if d*d>=scale:
                            continue
                        assert d*d<2*N//3
                        hist[j][d]+=1
                        if q in D:
                            c,e=ratio(d,scale)
                            assert 2*e<1
                            lo=a*(1-2*e)**2
                            hi=b*(1-2*c)**2
                            if (k+j)%2:
                                s[0]+=lo
                                s[1]+=hi
                            else:
                                s[0]-=hi
                                s[1]-=lo
        assert hist[0]==hist[1]
        if len(A)==4:
            assert side['left'][0]>0 and side['right'][0]>0
        else:
            assert side['left']==[0,0] and side['right'][0]*side['right'][1]>0
        tally[kind]=dict(frequencies=sorted(hist[0].items()),gap_trillionths={k:interval(*v) for k,v in side.items()})
    assert tally['fixed_N']['frequencies']==tally['actual_n']['frequencies']
    if len(A)==2:
        assert all(len(r)==3 for r in rows.values())
        assert prod(N-p for p in A)==prod(N-p for p in B)
    return dict(N=N,A=A,B=B,factors=rows,values=tally)

def main():
    x=dict(status='数值',scope=[
        '冻结后追加的独立核验，不计入隐藏程序的问价。地址为 X50 原窗中真实素数 p，n=N−p 平方自由。本表的差为 A 总和减 B 总和。每个给出的上下端点均再除以 10^12。',
        '旧读数为每个 d 的无权频次，其中 d|n 且 d²<scale。两侧逐 d 一样，同一例两种尺度的频次也一样。fixed_N 允许任意公共算术核 g(d)，包括 μ(d)(1−2 log d/log N)₊^r。actual_n 恢复逐行标准化，但未匹配任意依赖 n 的核 g(d,n)。',
        '加标项取 X50 §8 的 x_q C_{q,2}，只取 q=P⁻(n)，按 x_q 与 x_* 分成 left、right。x_q=log(q)/log(scale)。展开后为含 q 的小除数 d 上 −μ(d)x_q(1−2 log(d)/log(scale))² 的和。真实尺度在两例均取到差。',
        '四对四的模板取 a<b<c<d。A 的小因子形状为 abcd、a、b、c。B 为 d、ab、ac、bc。单个字母或双字母行还含一枚大素数。四因子行只保留四个单点和 ab、ac、bc。固定 N 下左侧差恰为 x_b(1−2 log(bc)/log N)²，来源是乘回 a 会越过平方根。右侧差为 x_c(1−2x_c)²−x_d(1−2x_d)²。',
        '两对两全在三因子层。37、41、43、101、179、461 出现次数相同，最小因子从 41、37 变成 43、37。41 和 43 的整数位长相同，这一对恰好揭示了离散化额外吞掉的差。',
        '每对都是对给定有限子袋的验证，不能更换 X50 全窗中的真素数标签。'
    ],rows=[run(*w) for w in DATA])
    b=(json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2)+'\n').encode()
    path=Path(__file__).with_suffix('.json')
    if '--emit' in sys.argv:path.write_bytes(b)
    elif '--check' in sys.argv:assert path.read_bytes()==b
    for r in x['rows']:
        print(r['N'],[v['gap_trillionths'] for v in r['values'].values()])

if __name__=='__main__':main()

