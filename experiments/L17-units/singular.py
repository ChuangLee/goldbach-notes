# L17: is r(alpha) (ordered reps by totally positive primes in Z[sqrt2]) explained by ideal data?
# reads dump (n a b r); computes HL-type singular factor S(alpha)=prod_{P | alpha, N(P)>2} (NP-1)/(NP-2)
# and shows (i) r is NOT a function of the norm alone, (ii) r/(S*n/log^2 n) concentrates.
import sys, math, numpy as np
from collections import defaultdict
rows=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
rows=[t for t in rows if t[1]%2==0 and t[0]>=1000]
def factor(n):
    f={}; p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def S(n,a,b):
    s=1.0
    for p in factor(n):
        if p==2: continue
        if p%8 in (3,5): q=p*p; s*=(q-1)/(q-2)          # inert, P=(p)
        else:
            k=2 if (a%p==0 and b%p==0) else 1            # split: both primes divide iff p | alpha
            s*=((p-1)/(p-2))**k
    return s
byn=defaultdict(list)
for n,a,b,r in rows: byn[n].append((a,b,r))
multi=[(n,v) for n,v in byn.items() if len(set(x[2] for x in v))>1]
print("norms >=1000 with a even: %d ; norms carrying >1 orbit: %d ; norms where r differs between orbits: %d"%(len(byn),sum(len(v)>1 for v in byn.values()),len(multi)))
for n,v in sorted(multi)[:6]: print("  norm",n,":",v)
n=np.array([t[0] for t in rows],float); r=np.array([t[3] for t in rows],float)
s=np.array([S(*t[:3]) for t in rows])
q0=r*np.log(n)**2/n; q1=q0/s
for name,q in (("r log^2 n / n",q0),("r log^2 n /(S n)",q1)):
    print("%-20s mean %.4f  std/mean %.4f  min %.4f  max %.4f"%(name,q.mean(),q.std()/q.mean(),q.min(),q.max()))
for lo,hi in ((1000,10000),(10000,50000),(50000,200001)):
    m=(n>=lo)&(n<hi); print("norm [%d,%d): r log^2 n/(S n): mean %.4f std/mean %.4f min %.4f ; min r/(S)=%.1f"%(lo,hi,q1[m].mean(),q1[m].std()/q1[m].mean(),q1[m].min(),(r[m]/s[m]).min()))
