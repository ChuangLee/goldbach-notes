# L17(d) continued: dilation correlations corr(z(N), z(kN)), k=2..12, under three normalizations:
#  A: prime-indicator counts vs S(N)*J(N)                  (L16)
#  B: same, minus Riemann term  -2 (J/N) sqrt(N)           (density of primes ~ (1-1/(2 sqrt m))/log m)
#  C: Lambda-weighted counts (primes only, weight log p log q) vs S(N)*N
# each: raw and after removing the mean over the class N mod 30030.
import numpy as np, math
X=6_000_000; lo,hi=300_000,500_000
s=np.ones(X+1,bool); s[:2]=False
for i in range(2,int(X**.5)+1):
    if s[i]: s[i*i::i]=False
n=1
while n<2*X+2: n*=2
def conv(v): F=np.fft.rfft(v,n); return np.fft.irfft(F*F,n)[:X+1]
r=np.rint(conv(s.astype(float)))
L=np.zeros(X+1); L[2:]=1/np.log(np.arange(2,X+1)); J=conv(L)
th=np.zeros(X+1); th[2:]=np.log(np.arange(2,X+1)); th*=s; rl=conv(th)
S=np.full(X+1,2*0.66016181584686957393)
for p in np.nonzero(s)[0]:
    if p>2: S[p::p]*=(p-1)/(p-2)
def z(idx,mode):
    f=idx.astype(float)
    if mode=="A": return (r[idx]-S[idx]*J[idx])/np.sqrt(S[idx]*J[idx])
    if mode=="B": return (r[idx]-S[idx]*J[idx]+2*J[idx]/np.sqrt(f))/np.sqrt(S[idx]*J[idx])
    if mode=="C": return (rl[idx]-S[idx]*f)/np.sqrt(S[idx]*f)/np.log(f)
def corr(x,y):
    x=x-x.mean(); y=y-y.mean(); return float((x*y).sum()/math.sqrt((x*x).sum()*(y*y).sum()))
def dm(idx,v,q=30030):
    c=idx%q; sums=np.bincount(c,weights=v,minlength=q); cnt=np.bincount(c,minlength=q); return v-sums[c]/np.maximum(cnt[c],1)
Ns=np.arange(lo,hi+1,2)
for mode in "ABC":
    z0=z(Ns,mode); print("mode %s: mean z %.3f, std z %.3f  (independent-prime model predicts std sqrt2=1.414)"%(mode,z0.mean(),z0.std()))
    print("   k : "+" ".join("%6d"%k for k in range(2,13)))
    print("  raw: "+" ".join("%6.3f"%corr(z0,z(k*Ns,mode)) for k in range(2,13)))
    print("  dem: "+" ".join("%6.3f"%corr(dm(Ns,z0),dm(k*Ns,z(k*Ns,mode))) for k in range(2,13)))
# controls: neighbours of 2N, and a random permutation
rng=np.random.default_rng(7); z0=dm(Ns,z(Ns,"A"))
print("controls (mode A, demeaned): 2N+2 %.3f, 2N-2 %.3f, 2N+30030 %.3f, shuffle %.3f; 1/sqrt(#)=%.4f"%(
  corr(z0,dm(2*Ns+2,z(2*Ns+2,"A"))),corr(z0,dm(2*Ns-2,z(2*Ns-2,"A"))),corr(z0,dm(2*Ns+30030,z(2*Ns+30030,"A"))),
  corr(z0,dm(rng.permutation(2*Ns),z(rng.permutation(2*Ns),"A"))),1/math.sqrt(len(Ns))))
# split by N mod 3
for c in (0,1,2):
    m=Ns%3==c; print("  N=%d mod 3: demeaned corr(z(N),z(2N)) = %.3f"%(c,corr(dm(Ns[m],z(Ns[m],"A")),dm(2*Ns[m],z(2*Ns[m],"A")))))
