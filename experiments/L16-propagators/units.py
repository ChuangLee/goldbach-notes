# 放宽「在扩域上」：Z[sqrt2] 的二元 Goldbach。alpha=a+b*sqrt2 全正(a>|b|sqrt2)，
# 见证 = (pi1,pi2) 全正素元, pi1+pi2=alpha。传播子：乘全正单位 eps^2=3+2sqrt2 (及共轭 b->-b)。
import numpy as np, sys, math
A=int(sys.argv[1]) if len(sys.argv)>1 else 700
B=int(A/math.sqrt(2))+1
def isprime_tab(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return s
pt=isprime_tab(A*A+5)
P=np.zeros((A+1,2*B+1))           # P[c,d+B]
TP=np.zeros((A+1,2*B+1),bool)
for c in range(1,A+1):
    for d in range(-B,B+1):
        n=c*c-2*d*d
        if n<=0: continue
        TP[c,d+B]=True
        if pt[n]: P[c,d+B]=1
        else:
            # 惯性素数 p 乘单位: norm=p^2, p|c, p|d, (c/p)^2-2(d/p)^2=1
            r=math.isqrt(n)
            if r*r==n and pt[r] and r%8 in (3,5) and c%r==0 and d%r==0: P[c,d+B]=1
F=np.fft.rfft2(P,s=(2*A+2,4*B+3))
R=np.rint(np.fft.irfft2(F*F,s=(2*A+2,4*B+3)))   # R[a, b+2B]
exc=[]; tot=0
for a in range(2,A+1,2):
    for b in range(-B,B+1):
        if a*a-2*b*b<=0: continue
        tot+=1
        if R[a,b+2*B]==0: exc.append((a,b))
print("box a<=%d: totally positive alpha with a even: %d ; exceptions: %d"%(A,tot,len(exc)))
E=set(exc)
norms=sorted(set(a*a-2*b*b for a,b in exc))
print("norms of exceptions:",norms[:60], "... max",norms[-1] if norms else None)
# 轨道闭合：eps^2*(a,b)=(3a+4b,2a+3b)
viol=0; chk=0
for a,b in exc:
    for (a2,b2) in ((3*a+4*b,2*a+3*b),(3*a-4*b,-2*a+3*b),(a,-b)):
        if 0<a2<=A:
            chk+=1
            if (a2,b2) not in E: viol+=1
print("orbit-closure checks (unit eps^2, eps^-2, conjugation): %d, violations: %d"%(chk,viol))
# 每个范数上：框内全正、a 偶的元素个数 vs 例外个数（例外是否占满整条轨道）
from collections import Counter
cn=Counter(a*a-2*b*b for a,b in exc); alln=Counter()
for a in range(2,A+1,2):
    for b in range(-B,B+1):
        n=a*a-2*b*b
        if n>0 and n<=max(norms): alln[n]+=1
print("norm: (#exceptions / #elements of that norm in box)")
print(", ".join("%d:%d/%d"%(n,cn[n],alln[n]) for n in norms))
# 模掉单位：例外轨道数（取 a 最小的代表）
reps=[(a,b) for a,b in exc if not (0<3*a-4*abs(b) < a)]
print("exception orbits (reduced reps: a minimal in orbit):",len(reps), sorted(reps)[:40])
# 最小表示数随范数的增长（a 偶，范数在区间内的最小 R）
for lo,hi in ((1,100),(100,400),(400,1600),(1600,6400),(6400,25600)):
    m=min((R[a,b+2*B] for a in range(2,A//3,2) for b in range(-B,B+1) if lo<=a*a-2*b*b<hi),default=None)
    print("norm in [%d,%d): min ordered rep count (a<=A/3) ="%(lo,hi),m)
