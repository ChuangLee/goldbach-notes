"""Weighted minimum-rank schedules for all finite ordered moment spaces.

The dynamic program uses ordered positions only; indexing is zero based.
Cost is sum_i w_i(rank_i - 1). Any positive lengths may be used as weights.
"""
from itertools import product,groupby
import json


def plan(weights, degree, trace=True):
    """Return extra cost and one optimal rank vector, O(n*(degree+1)) time."""
    n = len(weights)
    if (not n or min(weights)<=0 or not isinstance(degree,int) or degree<0):
        raise ValueError("positive weights and nonnegative integral degree required")
    ell = degree-degree//4
    if (degree==0 or (degree%2==0 and not trace) or n<=2*ell):
        return 0,[1]*n
    # DP(i,j) is the optimal saved mass for j pairs in the first i internal sites.
    dp = [[0]+[None]*(ell-1) for _ in range(n-1)]
    take = [[False]*ell for _ in range(n-1)]
    for i in range(2,n-1):
        for j in range(1,min(i//2+1,ell)):
            keep = dp[i-1][j]
            pair = dp[i-2][j-1]+weights[i]+weights[i-1]
            take[i][j] = keep is None or pair>keep
            dp[i][j] = pair if take[i][j] else keep
    i,j = n-2,ell-1
    extra = sum(weights[1:-1])-dp[i][j]
    ranks = [1]+[2]*(n-2)+[1]
    while j:
        if take[i][j]:
            ranks[i-1]=ranks[i]=1
            j -= 1
            i -= 2
        else:
            i -= 1
    assert sum(w*(r-1) for w,r in zip(weights,ranks))==extra
    return extra,ranks


def run():
    # Check optimum against *all* independent-set obstructions, not just facets.
    cases = 0
    for n in range(1,13):
        patterns = []
        for rs in product((1,2),repeat=n):
            a = sum((len(list(row))+1)//2 for value,row in groupby(rs[1:-1]) if value==1)
            patterns.append((a,rs))
        for i in range(4):
            weights = [1+((3*i+j*j+2*i*i*j)%11) for j in range(n)]
            if not i:
                weights = [1]*n
            for d,tr in product(range(n+1),(False,True)):
                ell = d-d//4
                free = n<=2*ell or not d or (not tr and d%2==0)
                best = 0 if free else min(sum(w for r,w in zip(rs,weights) if r==2)
                                          for a,rs in patterns if a<ell)
                extra,rs = plan(weights,d,tr)
                assert extra==best
                if not i:
                    assert extra==(0 if free else n-2*ell)
                cases+=1
    weights = [1,2,4,8,3,2,2,14,3,1,7,5,1,4,6,9]
    return dict(cases=cases,weights=weights,
                prices=[dict(d=d,trace=plan(weights,d),identity=plan(weights,d,False))
                        for d in range(10)])


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True))
