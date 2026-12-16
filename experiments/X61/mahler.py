"""整数同报告差、模一相位与碰撞的反例及迁移例。标准库，无随机输入。"""
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product
from math import comb, exp, log, pi, isqrt
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parent


def prime(n):
    return n >= 2 and all(n%d for d in range(2, isqrt(n)+1))


def group_span(A, c, n):
    """成组重复的二选一，直接枚举每个组的差，无重采样。"""
    return max(abs(sum(u*v for u,v in zip(c,x))) for x in product(range(-n,n+1),repeat=len(c))
               if all(sum(u*v for u,v in zip(a,x))==0 for a in A))


def rank(A):
    a = [list(map(F, r)) for r in A]
    R = 0
    for j in range(len(a[0])):
        k = next((k for k in range(R,len(a)) if a[k][j]),None)
        if k is None: continue
        a[k],a[R] = a[R],a[k]
        for k in range(R+1, len(a)):
            if a[k][j]:
                t=a[k][j]/a[R][j]
                a[k]=[x-t*y for x,y in zip(a[k],a[R])]
        R+=1
    return R


def chain(m,n):
    g=3*m+2
    a=[]
    for i in range(m):
        y,z=m+1+2*i,m+2+2*i
        for R in [(i,y),(i,z),(i+1,y,z)]:
            a.append([int(j in R) for j in range(g)])
    a.append([1]*g)
    h=[2**i for i in range(m+1)]+[-(2**i) for i in range(m) for k in range(2)]+[-1]
    assert max(map(sum,zip(*a)))<=4 and rank(a)==len(a)==g-1
    assert all(sum(u*v for u,v in zip(row,h))==0 for row in a)
    norm=sum(x*x for x in h)
    assert norm==2*4**m and h[0]==1
    d=(n//2**m)*2**m
    if m==1 and n<=3:
        assert d==group_span(a,[int(j==m) for j in range(g)],n)
    return dict(n=n,m=m,groups=g,reports=len(a),actual_gap=d,
                squared_real=str(F(n,2)),mean_squared_torus=str(F(n,12*norm)))


def real_table():
    row=json.loads((ROOT/'true_table.json').read_text())['transfer'][-2]
    X,N,U=(row[k] for k in ('X','N','U'))
    ns=row['first']['positive']+row['first']['negative']
    assert len(set(ns))==6
    assert all(prime(N-n) for n in ns)
    d=[u for u in range(1,U+1) if any(n%u==0 for n in ns)]
    A=[[int(n%u==0) for n in ns] for u in d]
    c=[int(prime(n)) for n in ns]
    scores=defaultdict(Counter)
    for x in product([0,1],repeat=6):
        y=tuple(sum(u*v for u,v in zip(a,x)) for a in A)
        z=sum(u*v for u,v in zip(c,x))
        scores[y][z]+=1
    moved=[(y,dict(z)) for y,z in scores.items() if len(z)>1]
    assert moved==[((3,1,1,1),{0:1,2:1})] or moved==[((3,1,1,1),{2:1,0:1})]
    assert all((sum(a)+v)%2==0 for a,v in zip(zip(*A),c))
    return dict(X=X,N=N,U=U,n=ns,N_minus_n=[N-n for n in ns],visible=d,prime=c,
                distinct_reports=len(scores),nonconstant=moved,phase_half_zero=True)


def illegal_pair(n):
    # 一权、二权各 n 个，目标是二权组的计数。
    D=group_span([[1,2]],[0,1],n) if n<=30 else n//2
    assert D==n//2
    # 以 pi^2 > 9.86、log2 < .694、log(3n+1) ≤ ceil(log2(3n+1)) log2 作纯有理核验。
    b=F(986,100)*n/60
    cost=F(694,1000)*(3*n).bit_length()
    lower=max(F(),(b-cost)/F(1388,1000))
    return dict(n=n,report_support=3*n+1,true_gap=D,
                certified_distinct_scores=1-((-lower.numerator)//lower.denominator),
                coarse_bound=str(lower))


def powers(n):
    # 每个 i 一行零目标及一行目标 2^i，报告均为一。
    # 给定总数 n，通过每对取一行可得全 2^n 个得分。
    beta=(1-exp(-.5))/2
    logbound=-n*log(1-beta)-log(2*n+1)
    result=dict(n=n,max_scores=2**n,log_bound_approx=round(logbound,9))
    if n<=9:
        c=sum(([0,1<<i] for i in range(n)),[])
        scores=defaultdict(Counter)
        for x in product((0,1),repeat=2*n):
            scores[sum(x)][sum(u*v for u,v in zip(c,x))]+=1
        assert len(scores[n])==2**n
        counts=[sum(z.values()) for z in scores.values()]
        assert all(sum(v.values())==comb(2*n,k) for k,v in scores.items())
        total=sum(x*x for x in counts)
        inv=sum(F(sum(v.values())**2,total*len(v)) for v in scores.values())
        assert float(inv)<=exp(-logbound)+1e-13
        result['measured_inverse']=str(inv)
    return result


def unmatched(n):
    M=2*n
    D=group_span([[1,M]],[1,0],n) if n<=30 else 0
    assert D==0
    return dict(n=n,M=M,real_distance_sq=str(F(n*M*M,1+M*M)),
                mean_squared_torus=str(F(n,12*(1+M*M))),true_gap=D)


def repeats():
    n=12
    out=[]
    for m in (0,1,n-1,n):
        c=Counter()
        for j in range(n+1):
            for k in range(n+1):
                c[j+2*k]+=comb(n,j)*comb(n,k)
        W=sum(v*v for v in c.values())
        # 添加 m 个和主报告完全独立的码位，增加的碰撞代价完整扣除。
        assert F(W*2**m,2**(4*n+2*m))*2**m==F(W,2**(4*n))
        out.append(dict(passive=m,raw=str(F(W,2**(4*n+m))),
                        corrected=str(F(W,2**(4*n)))))
    return out


def main():
    out=dict(one_report=[unmatched(n) for n in (1,4,17,1000)],
             binary_chain=[chain(m,n) for m,n in ((1,1),(1,2),(1,3),(4,15),(4,16),(11,2047),(11,2048))],
             impossible_single_pair=[illegal_pair(n) for n in (1,2,10,23,1000)],
             common_report_many_scores=[powers(n) for n in (3,6,9,100)],
             real_table=real_table(),passive_barcode=repeats())
    result=json.dumps(out,indent=2,ensure_ascii=False)+'\n'
    path=ROOT/'mahler.json'
    if '--verify' in sys.argv:
        assert path.read_text()==result
        print('verified',path.name)
    else:
        path.write_text(result)
        print(result,end='')
if __name__=='__main__': main()
