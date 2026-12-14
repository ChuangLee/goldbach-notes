"""Seed by the number of unblocked small summands, then change all large factors."""
import sys
import json
from pathlib import Path
from math import gcd, prod
from model import rows, odds, hit, crt

BASE = Path(__file__).parent
SIEVE = prod(odds(997))


def seed(s, y, T, priority):
    rr = list(rows(s,T))
    qs = odds(y)
    ws = []
    trace = []
    for q in qs:
        def score(w):
            left = [r for r in rr if not hit(s,w,r[1],r[2],q)]
            e = sum(a==0 for t,a,x in left)
            b = len(left)-e
            return priority*e+b, e, b, w, left
        _,e,b,w,rr = min(score(w) for w in range(q))
        trace.append([q,w,e,b])
        ws.append(w)
    return crt(qs,ws),trace,rr


def unresolved(n):
    return gcd(n,SIEVE)==1 and pow(2,n-1,n)==1


def trial(s, y, R, priority, lower, count):
    T = 3*R
    (base,period),trace,rr = seed(s,y,T,priority)
    start = -((3*base+s-lower)//(3*period))
    # A missing Fermat witness only hurts the search. Check selected N independently.
    edges = [x for t,a,x in rr if not a]
    inner = [(a,x) for t,a,x in rr if a]
    top, best, passed = 0,None,0
    for i in range(count):
        w = base+period*(start+i)
        n = 3*w+s
        e = next((p for p in edges if unresolved(n-p)),R+1)
        if 3*e<=top:
            continue
        if e>R:
            passed += 1
        t = 3*e if e<=R else T+1
        for a,x in inner:
            p = a*w+x
            if 3*x-a*s>=t:
                break
            if unresolved(p) and unresolved(n-p):
                t = 3*x-a*s
                break
        if t>top:
            top,best = t,(i,n)
            if top>T:
                break
    return dict(s=s,y=y,R=R,priority=priority,lower=str(lower),base=base,period=period,
                trace=trace,start=start,idx=best[0],N=str(best[1]),tested=i+1,
                edge_pass=passed,first_t_capped=top)


def run():
    from block import explore
    out = {'block':explore(), 'scans':[]}
    for args in [(2,37,3100,12,3*10**18,45000),(-2,37,3100,12,3*10**18,45000),
                 (2,41,4000,12,2*10**23,100000),(2,47,4300,12,10**21,485000),
                 (2,43,3800,12,10**22,500000),(2,47,4800,12,10**22,450000)]:
        out['scans'].append(trial(*args))
        print(out['scans'][-1]['N'],flush=True)
    data=json.dumps(out,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert data==(BASE/'search.json').read_text()
    else:
        (BASE/'search.json').write_text(data)


if __name__=='__main__':
    run()
