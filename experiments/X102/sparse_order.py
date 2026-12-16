"""Sparse relative-address sampling on reduced WORDS segments. No numpy dependency."""
from math import ceil, fsum, log
import json,sys
from pathlib import Path
from random import Random

from order_check import signaltable


def check(j,H,n=360):
    X=1<<j
    L,l=log(X),log(log(X))
    m=ceil(L**2*l**2)
    # These intervals are much shorter than the asymptotic segments. Work only with
    # s in their sum interval, adding one zero response for all other residues.
    start=X//8
    end=X-start-n+1
    U,V=signaltable(start,n,H),signaltable(end,n,H)
    weights=list(map(abs,U))
    M=fsum(weights)
    assert M>0
    scale=L**2*M/n
    clip=lambda v:max(-l,min(l,v))
    exact=[0.]*(2*n-1)
    expectation=[0.]*(2*n-1)
    for x,u in enumerate(U):
        for y,v in enumerate(V):
            exact[x+y]-=L**2*u*v/n
            expectation[x+y]-=scale*u*clip(v)/M
    def top(f):
        return max(0.,max(f))
    tests=[]
    for seed in (11,53,79):
        rng=Random(seed)
        xlist=rng.choices(range(n),weights=weights,k=m)
        x0=xlist[0]
        signed_counts=[0]*n
        for x in xlist:
            signed_counts[x]+=1 if U[x]>0 else -1
        full=[0.]*(2*n-1)
        for x,c in enumerate(signed_counts):
            if c:
                for y,v in enumerate(V):
                    full[x+y]-=scale*c*clip(v)/m
        relative=[0.]*(2*n-1)
        # The reader only sees x-x0 and sign, with the common mass normalization.
        for x in xlist:
            s=1 if U[x]>0 else -1
            delta=x-x0
            for y,v in enumerate(V):
                relative[(delta+y)%(2*n-1)]-=scale*s*clip(v)/m
        assert max(abs(relative[(i-x0)%(2*n-1)]-v) for i,v in enumerate(full))<1e-8
        tests.append(dict(seed=seed,distinct_x=len(set(xlist)),
                   sampled_max=round(top(relative),8),
                   max_error=round(max(abs(t-u) for t,u in zip(full,expectation)),8)))
    return dict(X=X,reduced_H=H,reduced_length=n,starts=[start,end],draws=m,
                nonzero_U=sum(w>1e-10 for w in weights),
                true_max=round(top(exact),8),clipped_max=round(top(expectation),8),
                tests=tests)


if __name__=='__main__':
    data=[check(17,13),check(20,19),check(24,29)]
    if sys.argv[1:]==['--verify']:
        assert json.loads(Path(__file__).with_suffix('.json').read_text())==data
        print('ok')
    else:
        print(json.dumps(data,indent=2))
