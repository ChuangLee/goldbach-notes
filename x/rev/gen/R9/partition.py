import numpy as np, math
X=4_200_000
om=np.zeros(X+1,dtype=np.int8)
rem=np.arange(X+1,dtype=np.int32)
for p in range(2,int(X**.5)+1):
    if rem[p]==p and om[p]==0:
        q=p
        while q<=X:
            om[q::q]+=1; q*=p
        # strip
# remaining large prime factor: numbers whose product of counted primes < n
# recompute via division
r=np.arange(X+1,dtype=np.int64)
for p in range(2,int(X**.5)+1):
    if om[p]==1:
        q=p
        while q<=X:
            r[q::q]//=p; q*=p
om+= (r>1).astype(np.int8)
def stats(N,world):
    a=np.arange(2,N-1)
    E=om[a].astype(int)+om[N-a].astype(int)-2
    if world=='odd':   # parity-fake: drop prime pairs, double the E=1... keep only odd energy
        E=E[E%2==1]
    A=np.bincount(E,minlength=40).astype(float)
    LL=math.log(math.log(N)); t=1/(2*LL)
    k=np.arange(len(A)); w=A*t**k
    Z=w.sum(); Z1=(k*w).sum(); Z2=(k*(k-1)*w).sum(); Z3=(k*(k-1)*(k-2)*w).sum()
    r0,r1,r2=Z1/Z,Z2/Z1,Z3/Z2
    P3=(Z-Z1+Z2/2-Z3/6)
    return A[0],r0,r1,r2,P3/Z, w[0]/Z, w[:5]/w[0] if w[0]>0 else w[:5]/w[1]
for N in [4096,65536,1048576,4194304,30030*4,2*3*5*7*11*13*17*2, 1000002,4000002,3999998]:
    for wd in ['real','odd']:
        A0,r0,r1,r2,P,share,prof=stats(N,wd)
        print(N,wd,int(A0),'r=%.3f %.3f %.3f'%(r0,r1,r2),'P3/Z=%.4f A0t0/Z=%.4f'%(P,share),'B' if (r0<=1.25 and r1>=.75 and r2<=1.25) else '-', np.round(prof,3))
