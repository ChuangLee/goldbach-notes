"""Exact disjoint true semiprime matching in MIRROR §9, with finite parameters."""
from collections import Counter
from math import log, fsum
from pathlib import Path
import json,sys


def trial(X):
    top=2*X
    prime=bytearray([1])*(top+1)
    prime[0]=prime[1]=0
    for p in range(2,top+1):
        if prime[p]:
            for x in range(p*p,top+1,p):
                prime[x]=0
    L=log(X)
    def rows(lo,hi):
        out={}
        for p in range(2,top+1):
            if p**4>=X:
                break
            if not prime[p] or p**5<=X:
                continue
            for q in range((lo+p-1)//p,hi//p+1):
                if not prime[q]:
                    continue
                assert q>p and p*q not in out and p**20>X
                out[p*q]=p
        return out
    left,right=rows(X//8,X//4),rows(X,5*X//4)
    original=[len(left),len(right)]
    K=int(L**(4/3))
    c=.004
    m=int(c*X/L**(7/3))
    assert m>0
    picked={}
    centres=[]
    means=[]
    minima=[]
    for _ in range(K):
        counts=Counter(a+b for a in left for b in right if a+b not in picked)
        n,num=max(counts.items(),key=lambda item:(item[1],-item[0]))
        assert X<=n<2*X and n%2==0 and num>=m
        pairs=[(a,n-a) for a in sorted(left) if n-a in right][:m]
        for a,b in pairs:
            left.pop(a)
            right.pop(b)
        picked[n]=pairs
        centres.append(n)
        means.append(-fsum(log(a)*log(b) for a,b in pairs))
        minima.append(num)
    return dict(X=X,original_counts=original,c=c,K=K,m=m,centres=centres,
                weakest_available=min(minima),example=list(picked[centres[0]][0]),
                max_abs_mean_over_X=round(max(map(abs,means))/X,12),
                fourth_of_means_over_X4=round(fsum((z/X)**4 for z in means),15))


if __name__=='__main__':
    data=[trial(1<<j) for j in (17,18)]
    if sys.argv[1:]==['--verify']:
        assert json.loads(Path(__file__).with_suffix('.json').read_text())==data
        print('ok')
    else:
        print(json.dumps(data,indent=2))
