# Levent round 8: "outer distribution matrix" of the prime code.
# rows: even N; columns k: c_k(N)=#{p<=N-2 prime: omega(N-p)=k} (z=N).
# (1) singular values of B=(c_k/pi(N)); (2) linear prediction of c_1 from c_2..c_K (held-out);
# (3) MacWilliams transform b_j=sum_k C(k,j)c_k = sum_{omega(d)=j}A_d vs independent local model pi*e_j(1/(q-1): q<=N, q∤N).
# fake world: keep only p with Omega(N-p) even.
# usage: python3 outer.py LO HI NSAMP
import numpy as np, sys
from math import comb
LO,HI,NS=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
M=HI
om=np.zeros(M+1,dtype=np.int8); Om=np.zeros(M+1,dtype=np.int8)
isp=np.ones(M+1,dtype=bool); isp[:2]=False
for p in range(2,M+1):
    if isp[p]:
        isp[2*p::p]=False; om[p::p]+=1
        q=p
        while q<=M: Om[q::q]+=1; q*=p
ps=np.nonzero(isp)[0]
rng=np.random.default_rng(8)
Ns=sorted(set((2*rng.integers(LO//2,HI//2,NS)).tolist()))
K=9; J=5
inv=1.0/(ps[1:]-1.0)   # odd primes
cumpow=[np.concatenate([[0],np.cumsum(inv**m)]) for m in range(1,J+1)]
def esym(pw):
    e=[1.0]
    for j in range(1,J+1):
        e.append(sum((-1)**(i-1)*e[j-i]*pw[i-1] for i in range(1,j+1))/j)
    return e
B=[];Bf=[];R=[]
for N in Ns:
    P=ps[:np.searchsorted(ps,N-1)]
    m=N-P; w=om[m]
    c=np.bincount(w,minlength=K+1)[:K+1].astype(float)
    ev=(Om[m]%2==0); cf=np.bincount(w[ev],minlength=K+1)[:K+1].astype(float)
    piN=len(P)
    B.append(c[1:]/piN); Bf.append(cf[1:]/max(1,ev.sum()))
    # model e_j over odd primes q<=N, q∤N
    idx=np.searchsorted(ps,N,side='right')-1   # number of odd primes <=N
    n=N; divs=[q for q in ps[1:200] if n%q==0]
    r=n
    for q in [2]+divs:
        while r%q==0: r//=q
    if r>1:
        # remaining prime factors > ps[199]
        f=3
        t=r
        for q in ps[200:]:
            if q*q>t: break
            if t%q==0:
                divs.append(int(q))
                while t%q==0: t//=q
        if t>1: divs.append(int(t))
    pw=[cumpow[i][idx]-sum(1.0/(q-1.0)**(i+1) for q in divs) for i in range(J)]
    e=esym(pw)
    cc=np.bincount(w).astype(float)
    b=[sum(comb(k,j)*cc[k] for k in range(len(cc))) for j in range(J+1)]
    R.append([b[j]/(piN*e[j]) for j in range(1,J+1)])
B=np.array(B);Bf=np.array(Bf);R=np.array(R)
print("samples",len(Ns),"range",LO,HI)
for name,X in (("true",B),("fake(Omega even)",Bf)):
    s=np.linalg.svd(X,compute_uv=False); print(name,"singular values / s0:",np.round(s/s[0],6).tolist())
    Xc=X-X.mean(0); s=np.linalg.svd(Xc,compute_uv=False); print(name,"centered sv / s0:",np.round(s/s[0],6).tolist())
# linear prediction of c_1/pi from c_2..c_K/pi (with intercept), train on first half (random split)
perm=rng.permutation(len(Ns)); tr,te=perm[:len(Ns)//2],perm[len(Ns)//2:]
for name,X in (("true",B),("fake",Bf)):
    for cols in ([1,2],[1,2,3],[1,2,3,4],[1,2,3,4,5,6]):
        A=np.c_[np.ones(len(X)),X[:,cols]]
        coef,*_=np.linalg.lstsq(A[tr],X[tr,0],rcond=None)
        pred=A[te]@coef; rel=np.abs(pred-X[te,0])/np.maximum(X[te,0],1e-12)
        print(name,"predict c1 from cols",[c+1 for c in cols],"held-out rel err: median %.4f max %.4f ; min pred/true %.4f"%(np.median(rel),rel.max(),(pred/np.maximum(X[te,0],1e-12)).min()))
print("c1/pi range true:",B[:,0].min(),B[:,0].max()," fake:",Bf[:,0].min(),Bf[:,0].max())
print("MacWilliams transform ratio b_j/(pi*e_j), j=1..5: mean",np.round(R.mean(0),4).tolist(),"min",np.round(R.min(0),4).tolist(),"max",np.round(R.max(0),4).tolist())
