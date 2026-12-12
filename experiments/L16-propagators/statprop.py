# 放宽「随机化/统计传播」：真素数。z(N)=(r(N)-HL(N))/sqrt(HL(N))，问 z(N) 与 z(phi(N)) 是否相关。
import numpy as np, math
X=6_000_000; lo,hi=500_000,1_200_000
s=np.ones(X+1,bool); s[:2]=False
for i in range(2,int(X**.5)+1):
    if s[i]: s[i*i::i]=False
n=1
while n<2*X+2: n*=2
F=np.fft.rfft(s.astype(float),n); r=np.rint(np.fft.irfft(F*F,n))[:X+1]
L=np.zeros(X+1); L[2:]=1/np.log(np.arange(2,X+1))
F=np.fft.rfft(L,n); J=np.fft.irfft(F*F,n)[:X+1]
C2=0.66016181584686957393
S=np.full(X+1,2*C2)
for p in np.nonzero(s)[0]:
    if p>2: S[p::p]*=(p-1)/(p-2)
HL=S*J
z=np.zeros(X+1); ev=np.arange(4,X+1,2); z[ev]=(r[ev]-HL[ev])/np.sqrt(HL[ev])
Ns=np.arange(lo,hi+1,2)
print("N in [%d,%d] even, %d points; mean z=%.4f, std z=%.4f"%(lo,hi,len(Ns),z[Ns].mean(),z[Ns].std()))
rng=np.random.default_rng(1)
def corr(x,y): 
    x=x-x.mean(); y=y-y.mean(); return float((x*y).sum()/math.sqrt((x*x).sum()*(y*y).sum()))
# 去掉按 gcd(N,2310) 分组的均值（E1 已知残差依赖 N mod 小素数）
def demean(idx):
    g=np.gcd(idx,2310); out=z[idx].copy()
    for v in np.unique(g):
        m=g==v; out[m]-=out[m].mean()
    return out
print("null: 1/sqrt(n) = %.4f"%(1/math.sqrt(len(Ns))))
print("%-10s %9s %9s"%("phi","corr","corr(demeaned by gcd(N,2310))"))
for name,f in [("N+2",lambda N:N+2),("N+4",lambda N:N+4),("N+6",lambda N:N+6),("N+30",lambda N:N+30),("N+210",lambda N:N+210),("N+2310",lambda N:N+2310),("N+30030",lambda N:N+30030),("2N",lambda N:2*N),("3N",lambda N:3*N),("4N",lambda N:4*N),("5N",lambda N:5*N),("shuffle",None)]:
    if f is None:
        M=rng.permutation(Ns)
    else: M=f(Ns)
    print("%-10s %9.4f %9.4f"%(name,corr(z[Ns],z[M]),corr(demean(Ns),demean(M))))
# 低频成分：z 的滑动平均（窗 w）的方差 vs 独立噪声预期 var/w
zz=demean(Ns)
for w in (10,100,1000,10000):
    k=len(zz)//w; mv=zz[:k*w].reshape(k,w).mean(1)
    print("block mean, w=%d: var*w/var(z) = %.3f (independent noise -> 1)"%(w,mv.var()*w/zz.var()))
# 补充：按 N mod 2310 的完整剩余类去均值后再看（区分「类均值」与「类内慢变成分」）
def demean_cls(idx,q=2310):
    c=idx%q; out=z[idx].copy()
    sums=np.bincount(c,weights=out,minlength=q); cnt=np.bincount(c,minlength=q)
    return out-sums[c]/cnt[c]
for name,f in [("N+2",lambda N:N+2),("N+6",lambda N:N+6),("N+210",lambda N:N+210),("N+2310",lambda N:N+2310),("N+30030",lambda N:N+30030),("2N",lambda N:2*N),("3N",lambda N:3*N),("5N",lambda N:5*N)]:
    M=f(Ns); print("class-demeaned (mod 2310) %-9s %9.4f"%(name,corr(demean_cls(Ns),demean_cls(M))))
