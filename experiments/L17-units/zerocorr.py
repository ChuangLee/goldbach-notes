# L17(d): is the ~ -0.1 correlation of standardized Goldbach residuals z(N), z(kN) (L16 statprop.py)
# an artefact of the main term?  Test: subtract the explicit-formula secondary term
#   C(N) = -2 (J(N)/N) * ( 2 sqrt(N) + 2 Re sum_{0<gamma<=G} N^rho / rho )      [heuristic, RH zeros]
# (cross term of the density 1/log m with the fluctuation -(m^{-1/2} + sum_rho m^{rho-1})/log m of the primes)
# and recompute the correlations.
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
S=np.full(X+1,2*0.66016181584686957393)
for p in np.nonzero(s)[0]:
    if p>2: S[p::p]*=(p-1)/(p-2)
HL=S*J
g=np.loadtxt("zeros.txt")
Ns=np.arange(lo,hi+1,2)
def osc(idx,G):
    lg=np.log(idx.astype(float)); out=np.zeros(len(idx))
    for gam in g[g<=G]:
        rho=0.5+1j*gam; out+=2*(np.exp(1j*gam*lg)/rho).real
    return out*np.sqrt(idx)
def zs(idx,G,sq=True):
    C=-2*(J[idx]/idx)*((2*np.sqrt(idx) if sq else 0)+ (osc(idx,G) if G>0 else 0))
    return (r[idx]-HL[idx]-C)/np.sqrt(HL[idx])
def corr(x,y):
    x=x-x.mean(); y=y-y.mean(); return float((x*y).sum()/math.sqrt((x*x).sum()*(y*y).sum()))
def dm(idx,v,q=2310):
    c=idx%q; sums=np.bincount(c,weights=v,minlength=q); cnt=np.bincount(c,minlength=q); return v-sums[c]/np.maximum(cnt[c],1)
maps=[("N+2",lambda N:N+2),("N+2310",lambda N:N+2310),("2N",lambda N:2*N),("3N",lambda N:3*N),("4N",lambda N:4*N),("5N",lambda N:5*N)]
print("%-34s mean z  std z  | "%"model"+"  ".join("%7s"%m[0] for m in maps)+"   (corr raw / corr after demeaning by N mod 2310)")
for name,G,sq in (("HL only (L16)",0,False),("HL + sqrt term",0,True),("HL + sqrt + zeros<=30 (3 zeros)",30,True),("HL + sqrt + zeros<=100",100,True),("HL + sqrt + zeros<=400",400,True)):
    z0=zs(Ns,G,sq); line="%-34s %6.3f %6.3f | "%(name,z0.mean(),z0.std())
    for mn,f in maps:
        M=f(Ns); z1=zs(M,G,sq); line+=" %6.3f/%6.3f"%(corr(z0,z1),corr(dm(Ns,z0),dm(M,z1)))
    print(line)
# direct regression of the HL residual on the predicted term
z0=zs(Ns,0,False); pred=(-2*(J[Ns]/Ns)*(2*np.sqrt(Ns)+osc(Ns,400)))/np.sqrt(HL[Ns])
A=np.vstack([pred,np.ones(len(Ns))]).T; coef=np.linalg.lstsq(A,z0,rcond=None)[0]
print("regression z_HL = a*pred + b: a=%.3f b=%.3f ; corr(z_HL,pred)=%.3f ; var explained %.3f"%(coef[0],coef[1],corr(z0,pred),corr(z0,pred)**2))
# predicted correlation of the oscillating term alone under k-dilation
for mn,f in maps[2:]:
    M=f(Ns); p1=(-2*(J[M]/M)*(osc(M,400)))/np.sqrt(HL[M]); p0=(-2*(J[Ns]/Ns)*(osc(Ns,400)))/np.sqrt(HL[Ns])
    print("  osc-term alone, corr(pred(N),pred(%s)) = %.3f"%(mn,corr(p0,p1)))
