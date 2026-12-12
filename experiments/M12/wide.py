"""Descend in budget. Infeasibility passes to every smaller budget."""
import sys
import json
import time
from bv import World,CUTS,budgets,rnd
from border import budget_cap


def scan(n,key,ix):
    w=World(n)
    a,b,r,c,E,H,inv=w.setup(**CUTS[key])
    alive=True
    for i in sorted(ix,reverse=True):
        eps=budgets(n)[i]
        start=time.monotonic()
        it=0
        if alive:
            v,x,it=budget_cap(a,b,r,c,E,H,w.size*eps,tol=2e-9,limit=280)
            alive=v is not None
            if alive:
                err=abs(a@x-b)
                assert max(err[:len(b)-H]-r[:len(b)-H])<1e-3
                assert err[:E].sum()<w.size*eps+1e-3
                if H:
                    assert (a[-H:]@x).max()<1e-3
        print(key,eps,rnd(v),it,round(time.monotonic()-start,3),file=sys.stderr,flush=True)
        print(json.dumps(dict(mode='bv',N=n,cut=key,eps=eps,Bstar=rnd(v),dead=not alive)),flush=True)


if __name__=='__main__':
    scan(int(sys.argv[1]),sys.argv[2],list(map(int,sys.argv[3:])) or range(6))
