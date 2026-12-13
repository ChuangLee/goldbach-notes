import numpy as np, math, random
X=1_010_000
spf=np.zeros(X+1,dtype=np.int32)
for p in range(2,X+1):
    if spf[p]==0: spf[p::p][spf[p::p]==0]=p
om=np.zeros(X+1,dtype=np.int8)
for n in range(2,X+1): om[n]=om[n//spf[n]]+1
spf=spf.tolist(); om=om.tolist()
def pf(n):
    s=[]
    while n>1:
        p=spf[n]; s.append(p)
        while n%p==0: n//=p
    return s
def succ(N,x):
    r=[]
    for p in pf(x):
        if x//p>=2: r.append(x//p)
    y=N-x
    for q in pf(y):
        if y//q>=2: r.append(N-y//q)
    return r
def E(N,x): return om[x]+om[N-x]-2
def greedy(N,x,rule):
    seen={x}; steps=0
    while True:
        e=E(N,x)
        if e==0: return ('sink',steps)
        S=succ(N,x)
        if rule=='minE':
            y=min(S,key=lambda s:(E(N,s),s))
            if E(N,y)>=e and rule=='strict': return ('stuck',steps)
        elif rule=='strict':
            y=min(S,key=lambda s:(E(N,s),s))
            if E(N,y)>=e: return ('stuck',steps)
        elif rule=='rand': y=random.choice(S)
        if rule!='strict' and y in seen and rule=='minE': return ('cycle',steps)
        seen.add(y); x=y; steps+=1
        if steps>100000: return ('long',steps)
random.seed(1)
for lo in [10_000,100_000,1_000_000]:
    Ns=range(lo,lo+2000,2)
    for rule in ['strict','minE','rand']:
        out={}; st=[]
        for N in Ns:
            for x0 in ([N//2, 2, N//3] if rule!='rand' else [N//2]):
                r,s=greedy(N,x0,rule); out[r]=out.get(r,0)+1
                if r=='sink': st.append(s)
        tot=sum(out.values())
        print(lo,rule,{k:round(v/tot,3) for k,v in out.items()},'mean steps to sink %.1f, max %d'%(np.mean(st),max(st)))
# drift: mean energy change of a uniformly random move from states of energy e (N=1e6)
N=1_000_000; acc={}
for x in random.sample(range(2,N-1),200000):
    e=E(N,x); 
    for s in succ(N,x):
        a=acc.setdefault(e,[0,0,0]); a[0]+=E(N,s)-e; a[1]+=1; a[2]+= E(N,s)<e
print('drift by energy (mean dE, share of moves that descend):',{e:(round(a[0]/a[1],2),round(a[2]/a[1],3)) for e,a in sorted(acc.items()) if e<=8 and a[1]>50})
