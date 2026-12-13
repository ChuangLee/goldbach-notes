# [A] 复核 x/ideas notes/fibres.md：素数顶点图 r --m--> s (r+ms=N)，S、T、K_{1/2}、Q
import sys, math, json
import numpy as np
from scipy.sparse import csr_matrix
def spf_sieve(N):
    spf=np.zeros(N+1,np.int64)
    for p in range(2,N+1):
        if spf[p]==0: spf[p::p]=np.where(spf[p::p]==0,p,spf[p::p])
        if p*p>N: break
    z=spf==0; z[:2]=False; spf[z]=np.nonzero(z)[0]
    return spf
def run(N):
    spf=spf_sieve(N)
    isp=(spf==np.arange(N+1)); isp[:2]=False
    V=[r for r in range(3,N-1) if isp[r] and N%r]
    idx={r:i for i,r in enumerate(V)}; n=len(V)
    R=[];C=[];Sv=[];Tv=[];unit=np.zeros(n)
    Trow=np.zeros(n)
    for i,r in enumerate(V):
        b=N-r; t=b; lb=math.log(b)
        while t>1:
            s=spf[t]; e=0
            while t%s==0: t//=s; e+=1
            m=b//s
            Sw=e*math.log(s)/lb; Tw=1.0/m
            R.append(i);C.append(idx[s]);Sv.append(Sw);Tv.append(Tw)
            Trow[i]+=Tw
            if m==1: unit[i]=1
    R=np.array(R);C=np.array(C);Sv=np.array(Sv);Tv=np.array(Tv)
    Kv=np.sqrt(Sv*Tv)
    K=csr_matrix((Kv,(R,C)),(n,n))
    nu=Tv<1
    Q=csr_matrix((Kv[nu],(R[nu],C[nu])),(n,n))
    Sm=csr_matrix((Sv,(R,C)),(n,n))
    one=np.ones(n)
    # 非单位行的 T 行和、Q 行和
    qrow=Q@one
    x=one.copy(); rho=0
    for _ in range(400):
        y=Q@x; s=np.linalg.norm(y)
        if s==0: rho=0;break
        rho=s/np.linalg.norm(x); x=y/s
    big=np.array(V)>N/2
    mu=big/big.sum()
    out={"N":N,"n":n,"unit_share":float(unit.mean()),"maxTrow_nonunit":float(Trow[unit==0].max()),
         "maxQrow":float(qrow.max()),"meanQrow":float(qrow.mean()),"rho(Q_1/2)":float(rho),"sqrt(8/15)":math.sqrt(8/15)}
    v=one.copy(); w=one.copy(); rows=[]
    for k in range(1,9):
        v=K@v; w=Q@w
        rows.append((k,round(float(mu@v),4),round(float(mu@w),6),round((8/15)**(k/2),4)))
    out["k, muK^k1, muQ^k1, (8/15)^(k/2)"]=rows
    # S 游走：从 r>N/2 均匀出发，k 步内进入单位行的概率
    p=mu.copy(); hit=[]
    for k in range(0,12):
        hit.append(round(float(p@unit),4)); p=p@Sm if False else Sm.T@p
    out["S-walk P(in unit rows) by step"]=hit
    return out
for N in map(int,sys.argv[1:]):
    print(json.dumps(run(N)))
