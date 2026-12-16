"""R31: parity window. rho_D(n)=sum_{d|n} chi_D(d). rho/2 odd <=> n = p^(4k+1) m^2 with p split.
T(N)=sum_{x+y=N, x=3(8), y=5(8)} rho_-8(x) rho_-4(y);  T/4 mod 2 = parity of count of
(x,y) both 'prime times square'.  Look for the law of T/4 mod 2 in N (N=0 mod 8)."""
import sys, numpy as np
M=int(sys.argv[1]) if len(sys.argv)>1 else 40000
def chi(D):
    m=abs(D); t=np.zeros(m,dtype=np.int64)
    if D==-4: t[1]=1;t[3]=-1
    if D==-8: t[1]=1;t[3]=1;t[5]=-1;t[7]=-1
    if D==8: t[1]=1;t[7]=1;t[3]=-1;t[5]=-1
    return t
def rho(D,M):
    t=chi(D); r=np.zeros(M+1,dtype=np.int64)
    for d in range(1,M+1):
        c=t[d%len(t)]
        if c: r[d::d]+=c
    return r
r8=rho(-8,M); r4=rho(-4,M)
spf=np.zeros(M+1,dtype=np.int64)
for i in range(2,M+1):
    if spf[i]==0: spf[i::i][spf[i::i]==0]=i
def fac(n):
    f={}
    while n>1:
        p=int(spf[n]); f[p]=f.get(p,0)+1; n//=p
    return f
isp=(spf==np.arange(M+1)); isp[:2]=False
out=[]
for N in range(8,M+1,8):
    xs=np.arange(3,N,8); ys=N-xs
    T=int((r8[xs]*r4[ys]).sum())
    Gp=int((isp[xs]&isp[ys]).sum())           # true prime pairs in the class
    Gs=int((((r8[xs]%4)==2)&((r4[ys]%4)==2)).sum())  # prime*square pairs
    assert T%4==0 and (T//4-Gs)%2==0
    out.append((N,T//4%2,Gs,Gp,fac(N)))
import collections
# law hunt: parity vs odd part of N mod 16, v2(N), squareness of odd part
tab=collections.Counter()
for N,b,Gs,Gp,f in out:
    v=f.get(2,0); o=N>>v
    sq=all(e%2==0 for p,e in f.items() if p>2)
    nd=1
    for p,e in f.items():
        if p>2: nd*=e+1
    tab[(min(v,6),o%8,nd%2 if nd%2 else ('even4' if nd%4==0 else 'even2'),b)]+=1
for k in sorted(tab,key=str): print(k,tab[k])
odd=[(N,Gs,Gp) for N,b,Gs,Gp,f in out if b]
print('odd-parity N:',len(odd),'of',len(out),'first',odd[:12])
print('odd parity with Gp==0:',[(N,Gs) for N,Gs,Gp in odd if Gp==0][:20])
