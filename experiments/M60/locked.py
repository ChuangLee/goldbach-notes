"""Keep N modulo both 210 and the frozen 515, then vary both orientation and anchor."""
import json
from math import isqrt, lcm
from words import HERE, indices, survivors, primes, passes


def find(s,first):
    values = [n for n,_ in s['rows']]+[3]
    z = sum(c<<i for i,(_,c) in enumerate(s['rows']))
    choice = [z,z^255,z^256,z^511]
    targets = {b:[n-2*((b>>i)&1) for i,n in enumerate(values)] for b in choice}
    step = lcm(210,515)
    sieve = [(p,pow(step,-1,p)) for p in primes(1200) if step%p]
    for j in range(103):
        r = (first+210*j)%step
        if any((r+h-n)%103==0 for n in values for h in (0,2)):
            continue
        found = {}
        for start in range(s['lo']+(r-s['lo'])%step,s['hi']+1,step*2000000):
            size = min(2000000,(s['hi']-start)//step+1)
            live = {}
            for b in choice:
                if b in found:
                    continue
                mask = -1
                for t in targets[b]:
                    if t not in live:
                        live[t] = survivors(start,size,t,sieve)
                    mask &= live[t]
                    if not mask:
                        break
                for i in indices(mask):
                    n0 = start+step*i
                    if (isqrt(n0)==isqrt(n0+2) and all(passes(n0-t) for t in targets[b])
                            and all(not passes(n0-2*n+2+t) for n,t in zip(values,targets[b]))):
                        found[b] = n0
                        break
            if len(found)==4:
                return dict(step=step,residue=r,masks=choice,N=[found[b] for b in choice])
    raise ValueError('no quartet in the declared box')


if __name__=='__main__':
    print(json.dumps(find(json.loads((HERE/'frozen.json').read_text()),
                          json.loads((HERE/'shift.json').read_text())['N']),separators=(',',':')))
