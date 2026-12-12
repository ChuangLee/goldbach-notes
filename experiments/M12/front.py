"""Find the first odd divisor row that closes the BV system."""
import json
import math
import sys
import time

from bv import budgets,World
from border import budget_cap


def threshold(n,i):
    w=World(n)
    eps=budgets(n)[i]
    lo,hi=0,w.g.base.shape[0]
    trace={}
    def solve(k):
        t=math.log(2*k-.5)/math.log(n) if k else 0.
        q=w.setup(t=t)
        assert q[0].shape[0]==lo_count+k
        start=time.monotonic()
        try:
            v,x,it=budget_cap(*q[:-1],eps*w.size,tol=5e-10,limit=175)
        except RuntimeError:
            v=w.solve(eps=eps,t=t)
        trace[2*k-1]=round(float(v),5) if v is not None else None
        print(2*k-1,trace[2*k-1],round(time.monotonic()-start,2),file=sys.stderr,flush=True)
        return v
    lo_count=hi
    assert solve(hi) is None
    while hi-lo>1:
        mid=(lo+hi)//2
        if solve(mid) is None:
            hi=mid
        else:
            lo=mid
    d=2*hi-1
    print(json.dumps(dict(N=n,eps=eps,first_d=d,theta=round(math.log(d)/math.log(n),7),
                          prev_Bstar=trace[d-2],path=trace)),flush=True)


if __name__=='__main__':
    threshold(int(sys.argv[1]),int(sys.argv[2]))
