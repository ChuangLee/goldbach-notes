"""Three paired primes. Finite search independent of the frozen-array exposure."""
from itertools import product
from math import gcd,isqrt,prod
import json
from trial import prime

SIX=(517061,519121,520151,522211,528391,529421)
NEAR=(31907,31957,31963,31973,31981,31991)


def cube(six=SIX):
    if len(six)!=6 or len(set(six))!=6 or any(not prime(p) for p in six):
        raise ValueError('need six distinct primes')
    return [(prod(six[2*i+b] for i,b in enumerate(w)),sum(w)%2) for w in product((0,1),repeat=3)]


def local(rows,h):
    return {p:sorted({(n-h*b)%p for n,b in rows}) for p in (2,3,5,7)}


def find(rows,h,blocks=200,chunk=2**20):
    """Sieve candidates N=C+i on the eight designated prime translates."""
    if h<=0 or h%2:
        raise ValueError('need positive even displacement')
    primes=[d for d in range(2,250) if prime(d)]
    forbidden={p:{(n-h*b)%p for n,b in rows} for p in primes}
    if any(len(roots)==p for p,roots in forbidden.items()):
        raise ValueError('local obstruction')
    first=max(n for n,_ in rows)*4//3+1
    end=min(n for n,_ in rows)*3//2-h+1
    if first-max(n for n,_ in rows)<=primes[-1]:
        raise ValueError('outside sieve regime')
    for l in range(first,min(end,first+blocks*chunk),chunk):
        size=min(end-l,chunk)
        survive=bytearray(b'\1')*size
        for p,roots in forbidden.items():
            for r in roots:
                a=(r-l)%p
                survive[a::p]=bytes((size+p-1-a)//p)
        i=survive.find(b'\1')
        while i>=0:
            N=l+i
            if (isqrt(N)==isqrt(N+h) and all(prime(N+h*b-n) for n,b in rows)
                    and all(not prime(N+h*(1-b)-n) for n,b in rows)):
                return N
            i=survive.find(b'\1',i+1)
    raise ValueError('search exhausted')


def witness(N):
    for p in range(3,10**6,2):
        if prime(p) and prime(N-p):
            return [p,N-p]
    raise ValueError('no short witness')


def report(rows,N,h):
    shifted=(N,N+h)
    assert all(3*n>=2*(N+h) and 4*n<3*N for n,_ in rows)
    assert isqrt(N)==isqrt(N+h)
    bits=[[int(prime(x-n)) for n,_ in rows] for x in shifted]
    assert bits==[[int(b==j) for _,b in rows] for j in (0,1)]
    return dict(N=list(shifted),H=h,bound=isqrt(N),mod515=[x%515 for x in shifted],
                goldbach=[witness(x) for x in shifted],prime=bits,
                reflected=[[x-n for n,_ in rows] for x in shifted])


def cases(search=False):
    found=[]
    for six,h,known in [(NEAR,2,43582997276238),(SIX,1030,191361476965354824)]:
        rows=cube(six)
        N=find(rows,h) if search else known
        assert N==known and all(gcd(n,M)==1 for n,_ in rows for M in (N,N+h))
        found.append(dict(primes=list(six),rows=[n for n,_ in rows],
                          **report(rows,N,h)))
    return found


if __name__=='__main__':
    import sys
    print(json.dumps(cases('--search' in sys.argv),indent=2))
