"""All cells use one scalar t. Small complete-Q tests and large lazy evaluation."""
from math import isqrt, gcd, prod
from pathlib import Path
import json
from power import primes


def covered(b,q,z):
    return all(gcd((z+a)*(z+a-b),q)>1 for a in range(b))


def read(b,w,enumerate_t=False):
    assert w>2 and w%2==0 and b>=2 and w%b==0
    n = b*w
    ps = [p for p in primes(isqrt(n)) if w%p]
    q = prod(ps)
    t = pow(w,-1,q)
    xs = [x for x in range(isqrt(n)+1,w//2) if gcd(w,x)==1]
    out = dict(b=b,W=w,N=n,factors=len(ps),bits=q.bit_length(),addresses=len(xs))
    if enumerate_t:
        assert q<500000
        allowed = [covered(b,q,z) for z in range(q)]
        ts = [i for i in range(q) if gcd(i,q)==1]
        out.update(Q=q,free=len(ts),steps=[])
        for x in xs:
            free = sum(allowed[x*i%q] for i in range(q) if gcd(i,q)==1)
            ts = [i for i in ts if allowed[x*i%q]]
            out['steps'].append([x,free,len(ts),t in ts])
            if not ts:
                break
    out['real_empty'] = sum(covered(b,q,t*x%q) for x in xs)
    return out


if __name__=='__main__':
    rows = [read(b,w,True) for b,w in [(2,120),(3,90),(4,120)]]
    rows.append(read(6,180180))
    print(rows)
    Path(__file__).with_name('couple.json').write_text(json.dumps(rows,indent=1)+'\n')
