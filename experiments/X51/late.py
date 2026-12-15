"""Separate generation of P2 companions, stopping at the second surviving edge."""
import numpy as np


def other_side(P,big,N,B,primes,cut=5):
    upper=(N-1)//(2*cut+1)
    Q=primes[(primes>B)&(primes<=upper)]
    owner=np.zeros(len(Q),dtype=np.int64)
    old=1
    found=[]
    while Q.size:
        active=old*Q<N
        done=(~active)&(owner>0)
        if done.any():
            for q,s in zip(Q[done],owner[done]):
                found.append([(old-3)//2,int(s),int(q)])
        if not active.any() or found:
            break
        Q,owner=Q[active],owner[active]
        y=N-old*Q
        edge=big[y]
        ok=(~edge)|((owner==0)&P[y]&(3*y>N)&(2*y<N))
        owner[edge]=old
        Q,owner=Q[ok],owner[ok]
        old+=2
    if found:
        k,s,q=min(found)
        return [N-s*q,q,s,k]
