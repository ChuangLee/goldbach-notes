# L22 (i): twin-type sums T_x(h)=sum_{n<=x-h} Lambda(n)Lambda(n+h); dilation h->kh at fixed x. Predictions in PREDICTIONS.txt (written first).
# RUN: tools/run-limited.sh -m 3 python3 experiments/L22-spectrum/twin.py
# Memory: rfft of 2^24 float64 (134MB) -> complex 2^23+1 (134MB) -> irfft 134MB; peak < 700MB. One x at a time.
import numpy as np, math, scipy.fft as sf
XM=8_000_000
s=np.ones(XM+1,dtype=bool); s[:2]=False
for i in range(2,int(XM**0.5)+1):
    if s[i]: s[i*i::i]=False
pr=np.nonzero(s)[0]; del s
lam0=np.zeros(XM+1); lam0[pr]=np.log(pr)
for p in pr[pr<=int(XM**0.5)]:
    q=int(p)*int(p)
    while q<=XM: lam0[q]=math.log(p); q*=int(p)
HM=XM//10
C2=0.6601618158468696
S=np.full(HM//2+1,2*C2)
for p in pr[1:]:
    p=int(p)
    if p>HM//2: break
    S[p::p]*=(p-1)/(p-2)
n=1<<24
ks=[2,3,4,5,6,7,9,11,13,15,17,19,23]
def Lam(k):
    for p in (2,3,5,7,11,13,17,19,23):
        q=p
        while q<k: q*=p
        if q==k: return math.log(p),p
    return 0.0,0
res={}
for x in (8_000_000,6_500_000,5_000_000,3_500_000):
    a=np.zeros(n); a[:x+1]=lam0[:x+1]
    Fq=sf.rfft(a,workers=2); del a
    Fq=(Fq*np.conj(Fq))
    T=sf.irfft(Fq,n=n,workers=2)[:HM+1].copy(); del Fq
    m=np.arange(1,HM//2+1); h=2*m
    y=np.zeros(HM//2+1); y[1:]=(T[h]-S[1:]*(x-h))/np.sqrt(S[1:]*(x-h))
    L=math.log(x)
    for frac in (10,40):
      for k in ks:
        H=x//(frac*k)//2          # m <= H  <=> k h <= x/frac
        mm=np.arange(500,H+1)
        if len(mm)<2000: continue
        for lab,sel in (("all",np.ones(len(mm),bool)),)+((("p|h",(2*mm)%Lam(k)[1]==0),("p-h",(2*mm)%Lam(k)[1]!=0)) if Lam(k)[1]>2 else ()):
            u=y[mm[sel]]; v=y[k*mm[sel]]
            res.setdefault((frac,k,lab),[]).append(((u*v).mean(),(u*v).mean()-u.mean()*v.mean(),(u*u).mean(),u.mean(),len(u),L))
    del T
print("# rows: frac(kh<=x/frac) k layer | raw E[y(h)y(kh)] averaged over 4 x (spread) | centred | Var y(h) | mean y | n per x | pred -2Lam/k*loc*(L-5.1) | goldbach-type -2Lam/sqrt k*loc*(L-5.1)")
for (frac,k,lab),v in sorted(res.items()):
    v=np.array(v); lam,p=Lam(k); L=v[:,5].mean()
    loc=1.0 if (p in (0,2) or lab=="p|h") else math.sqrt((p-2)/(p-1))
    if lab=="all" and p>2: loc=((p-2)/(p-1))*math.sqrt((p-2)/(p-1))+1/(p-1)   # crude average over h (density of p|h among even h is 1/p; weight ignored)
    print("%3d %3d %s  raw %+7.2f (%.2f)  cen %+7.2f  var %6.1f  mean %+5.2f  n %6d   pred %+6.2f   gb %+6.2f"%(frac,k,lab,v[:,0].mean(),v[:,0].std()/math.sqrt(len(v)),v[:,1].mean(),v[:,2].mean(),v[:,3].mean(),int(v[:,4].mean()),-2*lam/k*loc*(L-5.1),-2*lam/math.sqrt(k)*loc*(L-5.1)))
