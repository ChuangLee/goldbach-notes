# [A] 复核 x/ideas 的 G10/G12/G13/G14：互素样本、P_N、h=1/(2L) 上的三行读数（合计与分素数）
import sys, math, json
import numpy as np
def sieve(N):
    om=np.zeros(N+1,np.int16); big=np.ones(N+1,np.int32); rem=np.arange(N+1,dtype=np.int64)
    isp=np.ones(N+1,bool); isp[:2]=False
    for p in range(2,int(N**.5)+1):
        if isp[p]:
            isp[p*p::p]=False
            q=p
            while q<=N:
                om[q::q]+=1; rem[q::q]//=p; q*=p
            big[p::p]=p
    m=rem>1; om[m]+=1; big[m]=rem[m]
    return om,big,isp
def run(N):
    om,big,isp=sieve(N)
    u=om.astype(np.int64)-1
    a=np.arange(2,N-1); b=N-a
    cop=np.gcd(a,N)==1
    a=a[cop]; b=b[cop]
    K=u[a]+u[b]
    P=[p for p in range(2,int(N**.5)+1) if isp[p] and N%p]
    L=sum(1/p for p in P); h=1/(2*L)
    cnt=np.bincount(K).astype(float); k=np.arange(len(cnt))
    def F(t,j=0):
        c=cnt*h**k
        ff=np.ones_like(c)
        for i in range(j): ff=ff*(k-i)
        e=np.where(k-j>=0,float(t)**np.maximum(k-j,0),0)
        return float((c*ff*e).sum())
    A0=cnt[0]; F1=F(1); M=F(1,1)
    out={"N":N,"L":round(L,4),"A0/F1":A0/F1,"M/F1":M/F1,"F''(1)/M":F(1,2)/M,
         "F''(2/3)/F'(2/3)":F(2/3,2)/F(2/3,1),"F''(2/3)/M":F(2/3,2)/M}
    # 分素数
    D={"r1":0.,"r2":0.,"r3":0.}; worst=[]
    B1=[F1, M, (2/3)*F(2/3,1)]
    acc=[0.,0.,0.]
    for p in P:
        v=np.arange(2,(N-2)//p+1); aa=N-p*v
        ok=(aa>=2)&(np.gcd(aa,N)==1); v=v[ok]; aa=aa[ok]
        n=p*v
        # v_p(n)
        vp=np.zeros(len(n),np.int64); t=n.copy()
        while True:
            m=(t%p==0)
            if not m.any(): break
            vp[m]+=1; t[m]//=p
        kap=vp-(big[n]==p)
        kk=u[aa]+u[v]
        r1=float((kap*h**kk).sum()); r2=float((kap*kk*h**kk).sum()); r3=float((kap*kk*(2*h/3)**kk).sum())
        acc[0]+=r1;acc[1]+=r2;acc[2]+=r3
        e=[p*r1/B1[0]-1,p*r2/B1[1]-1,p*r3/B1[2]-1]
        D["r1"]+=max(r1-B1[0]/p,0); D["r2"]+=max(r2-B1[1]/p,0); D["r3"]+=max(B1[2]/p-r3,0)
        worst.append((p,[round(x,3) for x in e]))
    out["D+1/(L B1)  (<=1/3)"]=D["r1"]/(L*B1[0])
    out["D+2/(L B1)  (<=1/6)"]=D["r2"]/(L*B1[1])
    out["D-3/(L B1)  (<=1/6)"]=D["r3"]/(L*B1[2])
    out["check 2hΣBp(1)=F'(1)"]=2*h*acc[0]/M
    out["e_p small"]=worst[:6]; out["e_p large"]=worst[-3:]
    # G14
    tau=2/3; bq=(1-math.exp(-tau))/tau
    out["G14 1-(M/F1)*b(2/3)"]=1-(M/F1)*bq
    return out
for N in map(int,sys.argv[1:]):
    r=run(N); print(json.dumps(r,ensure_ascii=False))
