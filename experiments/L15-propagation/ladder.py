# Z/m 分次阶梯：A_m={n>=1: Omega(n)=1 mod m}；E_m(X)={N<=X: N 不在 A_m+A_m}
import numpy as np, sys
X=int(sys.argv[1]) if len(sys.argv)>1 else 200000
Om=np.zeros(X+1,dtype=np.int32)
rem=np.arange(X+1)
for p in range(2,X+1):
    if rem[p]==p and Om[p]==0 or (rem[p]>1 and all(p%q for q in range(2,int(p**.5)+1))):
        pk=p
        while pk<=X:
            Om[pk::pk]+=1; pk*=p
for m in [2,3,4,5,6,8,12,0]:
    ind=(Om==1) if m==0 else (Om%m==1%m)
    ind[0]=False
    f=ind.astype(np.float64)
    n=1
    while n<2*X+2: n*=2
    F=np.fft.rfft(f,n); r=np.rint(np.fft.irfft(F*F,n))[:X+1]
    exc=[N for N in range(2,X+1) if r[N]==0]
    exc_even=[N for N in exc if N%2==0]
    print("m=%s (0=primes)"%m,"|A|=",int(ind.sum()),"exceptions<=X:",len(exc),"largest:",exc[-12:] if len(exc)<400 else ("many, even ones:",len(exc_even),exc_even[-8:]))
