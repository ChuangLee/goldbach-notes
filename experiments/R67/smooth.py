# G_N = prod_{p<=N/2}(N-p).  Goldbach(N) fails  <=>  G_N is (N/3)-smooth.
# mass split of log G_N per prime p<=N/2:  small = sum over q^k | N-p, q<=N/3 ; big = log(N-p) if N-p prime.
# memory: sieve of N bytes, N<=4e6 -> <50MB
import numpy as np, math, json, sys
def run(N):
    s=np.ones(N+1,dtype=bool); s[:2]=False
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=False
    P=np.nonzero(s[:N//2+1])[0]; P=P[P>2]
    n=N-P; big=s[n]
    tot=np.log(n).sum(); bigm=np.log(n[big]).sum()
    # singular series
    S=2*0.6601618158
    m=N; q=3
    while q*q<=m:
        if m%q==0:
            S*=(q-1)/(q-2)
            while m%q==0: m//=q
        q+=2
    while m%2==0: m//=2
    if m>2: S*=(m-1)/(m-2)
    return dict(N=N,pi=len(P),tot_per=tot/len(P),big_per=bigm/len(P),small_per=(tot-bigm)/len(P),logN=math.log(N),S=S,r=int(big.sum()))
out=[run(N) for N in (10**5,10**5+2,2**17,10**6,10**6+2,2**20,30030*100,4*10**6)]
json.dump(out,open(sys.argv[1],'w'),indent=1)
for o in out: print({k:(round(v,4) if isinstance(v,float) else v) for k,v in o.items()})
