# L22 (v): dilation spectrum of E(u)=e^{-u/2}(psi(e^u)-e^u). B-type calibration, closed form under RH (notes/55 §2).
# RUN: tools/run-limited.sh -m 3 python3 experiments/L22-spectrum/psi.py   Memory: sieve bool 64MB, lam float64 512MB -> cumsum in place; peak ~1.2G.
import numpy as np, math
M=64_000_000
s=np.ones(M+1,dtype=bool); s[:2]=False
for i in range(2,int(M**0.5)+1):
    if s[i]: s[i*i::i]=False
pr=np.nonzero(s)[0]; del s
psi=np.zeros(M+1,dtype=np.float64); psi[pr]=np.log(pr)
for p in pr[pr<=int(M**0.5)]:
    q=int(p)*int(p)
    while q<=M: psi[q]=math.log(p); q*=int(p)
lam_small=psi[:200].copy()
np.cumsum(psi,out=psi)
gE=0.5772156649015329
def F(k):
    ps=lam_small[1:k+1].sum(); sl=sum(lam_small[n]/n for n in range(1,k+1))
    if k==1: return 2+gE-math.log(4*math.pi)
    return (k-ps-math.log(2*math.pi)-0.5*math.log(1-k**-2.0))/math.sqrt(k)+math.sqrt(k)*(sl-math.log(k)+gE-math.atanh(1/k)+1/k)
ks=[2,3,4,5,6,7,8,9,10,11,12,13,16,17,30,32]
pred={k:F(k)/F(1) for k in ks}
print("# F(1)=%.5f ; predictions f(k)=F(k)/F(1) computed before measuring"%F(1))
u0,u1=math.log(1e3),math.log(M/32)-1e-9
n=4_000_000
u=np.linspace(u0,u1,n); w=np.sin(math.pi*(u-u0)/(u1-u0))**2; w/=w.sum()
x=np.exp(u)
E=(psi[np.floor(x).astype(np.int64)]-x)/np.sqrt(x)
v=(w*E*E).sum()
print("# var (Hann window in u over [log 1e3, log 2e6]) = %.5f  (pred %.5f)"%(v,F(1)))
print("# k   pred     measured cov/var   (-Lambda(k)/sqrt k)/F(1) for comparison")
for k in ks:
    Ek=(psi[np.floor(k*x).astype(np.int64)]-k*x)/np.sqrt(k*x)
    c=(w*E*Ek).sum()
    print("%3d  %+.4f   %+.4f      %+.3f"%(k,pred[k],c/v,-lam_small[k]/math.sqrt(k)/F(1)))
