# RUN: tools/run-limited.sh -m 1 python3 experiments/R61/half.py
# theta(n) = sum_{d|n, d<sqrt n} mu(d); squarefree n with even omega>=2 must give 0, primes give 1.
import collections
N=200000
mu=[1]*(N+1);om=[0]*(N+1);sq=[True]*(N+1)
for p in range(2,N+1):
    if om[p]==0:
        for m in range(p,N+1,p): om[m]+=1; mu[m]=-mu[m]
        for m in range(p*p,N+1,p*p): sq[m]=False
T=[0]*(N+1)
for d in range(1,int(N**.5)+1):
    if sq[d]:
        for m in range((d*d)//d*d+d,N+1,d):
            if d*d<m: T[m]+=mu[d]
print('even-omega violations',sum(1 for n in range(2,N+1) if sq[n] and om[n]%2==0 and T[n]!=0))
print('odd-omega values',sorted(collections.Counter(T[n] for n in range(2,N+1) if sq[n] and om[n]%2==1).items()))
