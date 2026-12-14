"""Verify every prime by full factorization of p-1 and orders in the unit group.
Every composite comes with a proper factor. No Miller-Rabin decisions here.
"""
from collections import Counter
import json
from math import gcd,isqrt,prod
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sieve(limit):
    marked = bytearray(limit+1)
    for p in range(2,limit+1):
        if not marked[p]:
            yield p
            if p*p<=limit:
                marked[p*p::p] = b'\1'*(1+(limit-p*p)//p)


def factors(v,primes):
    out = []
    for p in primes:
        if p*p>v:
            break
        while v%p==0:
            out.append(p)
            v //= p
    if v!=1:
        out.append(v)
    return out


def prove(p,primes):
    parts = factors(p-1,primes)
    assert prod(parts)==p-1
    # Each entire prime power in p-1 divides some unit order, hence divides phi(p).
    for q in set(parts):
        if not any(pow(a,p-1,p)==1 and pow(a,(p-1)//q,p)!=1 for a in range(2,257)):
            raise ValueError(f'order witness missing for {p},{q}')


def verify(cube,w,locked=False):
    nums = [n for n,_ in cube['rows']]+[3]
    if locked:
        z = sum(c<<i for i,(_,c) in enumerate(cube['rows']))
        masks = w['masks']
        assert masks==[z,z^255,z^256,z^511]
        assert w['step']==21630 and 0<=w['residue']<w['step']
    else:
        assert nums==w['order'] and w['step']==210 and w['rough']==7
        masks = range(1<<len(nums))
    assert len(set(w['N']))==len(w['N'])==len(masks)
    assert all(type(n)==int and cube['lo']<=n<=cube['hi'] for n in w['N'])
    ps = list(sieve(isqrt(cube['hi']+2)+1))
    wheel = prod(p for p in ps if p<=7)
    count = Counter()
    witnesses = []
    for mask,N in zip(masks,w['N']):
        assert N%210==200
        if locked:
            assert N%w['step']==w['residue']
        assert N%2==0 and isqrt(N)==isqrt(N+2)
        count[N%w['step']] += 1
        divs = []
        for i,n in enumerate(nums):
            c = mask>>i & 1
            p,u = N+2*c-n,N+2*(1-c)-n
            assert gcd(p*u,wheel)==1
            if n!=3:
                assert all(t<4*(t-n) and 3*(t-n)<=t for t in (N,N+2))
            prove(p,ps)
            f = next(q for q in ps if u%q==0)
            assert 1<f<u
            divs.append(f)
        witnesses.append(divs)
    return dict(words=len(w['N']),primes=len(w['N'])*len(nums),
                residues=sorted(count.items()),N_mod_210=sorted({n%210 for n in w['N']}),
                factors=witnesses)


if __name__=='__main__':
    cube = json.loads((HERE/'frozen.json').read_text())
    data = verify(cube,json.loads((HERE/'words.json').read_text()))
    data['locked'] = verify(cube,json.loads((HERE/'locked.json').read_text()),True)
    print(json.dumps(data,separators=(',',':')))
