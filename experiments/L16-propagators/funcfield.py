# 放宽「在函数域上」：F_q[t]。N 首一 n 次；见证 = (P1,P2)，P1 首一 n 次不可约，P2 不可约、次数<n，P1+P2=N。
# 传播子：仿射代换 t -> a t + b（再除以 a^n 归一），群阶 q(q-1)。
import sys, itertools
from collections import Counter
q=int(sys.argv[1]); nmax=int(sys.argv[2])
def deg(f):
    d=-1
    while f: f//=q; d+=1
    return d
def coeffs(f):
    c=[]
    while f: c.append(f%q); f//=q
    return c
def frm(c):
    f=0
    for x in reversed(c): f=f*q+x%q
    return f
def mul(f,g):
    a=coeffs(f); b=coeffs(g); c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): c[i+j]=(c[i+j]+x*y)%q
    return frm(c)
def sub(f,g):
    a=coeffs(f); b=coeffs(g); L=max(len(a),len(b)); a+=[0]*(L-len(a)); b+=[0]*(L-len(b))
    return frm([(x-y)%q for x,y in zip(a,b)])
def subst(f,a,b):   # f(a t + b)
    c=coeffs(f); res=0; lin=frm([b,a])
    for x in reversed(c):
        res=mul(res,lin) if res else 0
        res=frm([(y+ (x if i==0 else 0))%q for i,y in enumerate(coeffs(res) or [0])])
    return res
def scal(f,s): return frm([(x*s)%q for x in coeffs(f)])
M=q**(nmax+1)
red=bytearray(M)   # 可约标记
monic=[f for f in range(q,M) if coeffs(f)[-1]==1]
for f in monic:
    df=deg(f)
    for g in monic:
        if g<f: continue
        if df+deg(g)>nmax: break
        h=mul(f,g)
        for s in range(1,q): red[scal(h,s)]=1
irr=lambda f: f>=q and not red[f]
inv={s:pow(s,q-2,q) for s in range(1,q)}
for n in range(2,nmax+1):
    Ns=[f for f in range(q**n,2*q**n)]
    P1=[f for f in Ns if irr(f)]
    r={}
    for N in Ns:
        r[N]=sum(1 for p in P1 if irr(sub(N,p)))
    E=[N for N in Ns if r[N]==0]
    # 轨道
    seen=set(); orbs=[]; viol=0
    for N in E:
        if N in seen: continue
        orb=set()
        for a in range(1,q):
            for b in range(q):
                N2=scal(subst(N,a,b),inv[pow(a,n,q)])
                orb.add(N2)
                if r[N2]!=0: viol+=1
        seen|=orb; orbs.append(len(orb))
    # 全体 N 上 r 是否沿轨道恒定
    bad=0
    for N in Ns[:: max(1,len(Ns)//300)]:
        for a in range(1,q):
            for b in range(q):
                if r[scal(subst(N,a,b),inv[pow(a,n,q)])]!=r[N]: bad+=1
    print("q=%d n=%d: monic N: %d, monic irreducible deg n: %d, min r=%d, exceptions: %d, orbit sizes %s, closure violations %d, r-not-constant-on-orbit %d"%(q,n,len(Ns),len(P1),min(r.values()),len(E),sorted(Counter(orbs).items()),viol,bad))
