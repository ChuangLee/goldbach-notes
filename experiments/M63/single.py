"""Certify a concrete N past the obstruction to covering by the fixed small-prime menu."""
import json
from hashlib import sha256
from math import gcd,prod
from window import HERE, P, Z, primes, emit


def sample():
    d=json.loads((HERE/'boundary.json').read_text())
    N=int(d['blank']['N00'],16)
    assert N%4==0 and N//47-32>130000
    Q=prod(p for p in P if p<=Z)
    tests=[]
    digest=sha256()
    previous=None
    for i,r in enumerate(primes(130000)):
        b=N-r
        h=gcd(b,Q)
        if h>1:
            assert h<b
        else:
            assert 2<r<b and b%2
            residue=pow(2,b-1,b)
            if residue==1:
                assert r>d['dual']['last'] and previous is not None
                return dict(N=hex(N),mask=0,last=previous,first=r,primes=i,factored=i-len(tests),
                            fermat=tests,digest=digest.hexdigest(),disjoint_odd=i-1-10,
                            remaining00=hex(N//4-1-11139-(i-1-10)))
            tests.append(r)
            digest.update((hex(residue)+'\n').encode())
        previous=r
    raise ValueError('raise the search ceiling')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('checks require Python without -O')
    d=sample()
    print(d['last'],d['first'],d['primes'],d['factored'],len(d['fermat']))
    emit('single',d)
