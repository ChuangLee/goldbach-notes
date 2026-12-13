import numpy as np, math, sys
from collections import deque
X=1_100_000
spf=np.zeros(X+1,dtype=np.int32)
for p in range(2,X+1):
    if spf[p]==0:
        spf[p::p][spf[p::p]==0]=p
om=np.zeros(X+1,dtype=np.int8)
for n in range(2,X+1): om[n]=om[n//spf[n]]+1
def pf(n):
    s=set()
    while n>1: s.add(int(spf[n])); n//=int(spf[n])
    return s
def run(N):
    a=np.arange(0,N+1)
    E=np.full(N+1,99); idx=np.arange(2,N-1); E[idx]=om[idx].astype(int)+om[N-idx].astype(int)-2
    LL=math.log(math.log(N)); t=1/(2*LL)
    k=np.arange(40); A=np.bincount(E[idx],minlength=40)[:40].astype(float); c=A*t**k
    F1=c.sum(); Fp=(k*c).sum(); Fpp=(k*(k-1)*c*(2/3.)**np.maximum(k-2,0)).sum()
    # graph: state a -> a/p (p|a, a/p>=2) ; a -> N-(N-a)/q
    succ=[[] for _ in range(N+1)]
    for x in range(2,N-1):
        for p in pf(x):
            if x//p>=2: succ[x].append(x//p)
        y=N-x
        for q in pf(y):
            if y//q>=2: succ[x].append(N-y//q)
    sinks=[x for x in range(2,N-1) if E[x]==0]
    # reverse BFS from sinks
    pred=[[] for _ in range(N+1)]
    for x in range(2,N-1):
        for s in succ[x]: pred[s].append(x)
    dist=np.full(N+1,-1); dq=deque(sinks)
    for s in sinks: dist[s]=0
    while dq:
        x=dq.popleft()
        for y in pred[x]:
            if dist[y]<0: dist[y]=dist[x]+1; dq.append(y)
    d=dist[2:N-1]
    # local minima: non-sink states with no move to strictly lower energy
    lm=sum(1 for x in range(2,N-1) if E[x]>0 and all(E[s]>=E[x] for s in succ[x]))
    # monotone reach: can reach sink by strictly decreasing energy path
    mono=np.zeros(N+1,bool)
    order=sorted(range(2,N-1),key=lambda x:E[x])
    for x in order:
        mono[x]= E[x]==0 or any(mono[s] and E[s]<E[x] for s in succ[x])
    # natural migration load: marked (x, prime-factor slot on either side) -> target succ; equal split of E(x) marks over succ moves (with multiplicity ignoring repeated primes)
    w=np.zeros(N+1); w[idx]=t**E[idx].astype(float)
    load=np.zeros(N+1)
    for x in range(2,N-1):
        if E[x]>0 and succ[x]:
            sh=E[x]*w[x]/len(succ[x])
            for s in succ[x]: load[s]+=sh
    ratio=load[idx]/w[idx]
    print(N,'pairs',len(sinks),'| cond1 4F>=3F\':',round(4*F1/(3*Fp),3),' cond2 2F\'\'(2/3)/F\':',round(2*Fpp/Fp,3),' combined(4F-4F\'+2F\'\')/4c0:',round((4*F1-4*Fp+2*Fpp)/(4*c[0]),3))
    print('   reach sink: %.4f  max dist %d  mean %.2f | monotone-descent reach %.4f | nonsink local minima %.4f | load/weight: max %.1f  p99 %.2f  share of states >4/3: %.3f, weighted mean %.3f'%((d>=0).mean(),d.max(),d[d>=0].mean(),mono[2:N-1].mean(),lm/(N-3),ratio.max(),np.quantile(ratio,.99),(ratio>4/3).mean(),load.sum()/w.sum()))
for N in [4096,65536,120120,510510,1000002,1048576]: run(N)
