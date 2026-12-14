"""Search whole layers of (Z/2^k)^* in increasing multiplicative order."""
import json
from math import gcd, isqrt
from pathlib import Path


def primes(x):
    s = bytearray(b'\1') * (x + 1)
    for p in range(2, isqrt(x) + 1):
        if s[p]:
            s[p*p::p] = bytes((x-p*p)//p+1)
    return [i for i in range(2, x+1) if s[i]]


def trace(u, k, n):
    # Trace of the 2^k-th power of the determinant-one companion matrix.
    for _ in range(k):
        u = (u*u - 2) % n
    return u


def cheb(u, a, n):
    # V_a(u,1), via (V_j, V_{j+1}).
    x, y = 2, u
    for b in bin(a)[2:]:
        cross = (x*y-u) % n
        x, y = ((x*x-2) % n, cross) if b == '0' else (cross, (y*y-2) % n)
    return x


def certificate(a, t, sign):
    n = (a << t) + sign
    if n >= (2**t-1)**2:
        raise ValueError('use a longer 2-part')
    for u in range(2, 128):
        if sign > 0:
            if pow(u, (n-1)//2, n) == n-1:
                return u
        elif gcd(u*u-4, n) == 1 and trace(cheb(u, a, n), t-1, n) == n-2:
            return u
    raise ArithmeticError((a, t, sign))


def reject(n):
    # Each True is a proof of compositeness. Never accept on a probable-prime test.
    return pow(2, n-1, n) != 1 or pow(3, n-1, n) != 1


def sieve(t, m, small):
    # Row j means a=2j+1. Strike both endpoints in a single mask.
    size = m//2
    keep = bytearray(b'\1') * size
    for p in small:
        v = pow(2, -t, p)
        for a in (-v, m-v):
            start = ((a-1)*((p+1)//2)) % p
            if start < size:
                keep[start::p] = bytes(1+(size-1-start)//p)
    return keep


def scan(k, stop, small):
    if k <= 2*stop+2 or (small and small[-1] >= 2**(k-stop)-1):
        raise ValueError('sieve/certificate range')
    work = 0
    for h in range(1, stop+1):
        m, t = 2**h, k-h
        keep = sieve(t, m, small)
        j = keep.find(1)
        while j >= 0:
            work += 1
            a = 2*j+1
            if not reject((a << t)+1) and not reject(((m-a) << t)-1):
                return [k, h, a, certificate(a, t, 1), certificate(m-a, t, -1), work]
            j = keep.find(1, j+1)
    return [k, None, None, None, None, work]


def search():
    small = primes(2000)[1:]
    data = [scan(k, 22, small) for k in range(256, 513)]
    return {'fields':['k','h','a','proth','lucas_trace','tested_after_sieve'],
            'stop':22,'sieve':2000,'rows':data}


if __name__ == '__main__':
    data = search()
    print(sorted(data['rows'], key=lambda v: (-int(v[1] or 23),v[0]))[:8],flush=True)
    Path(__file__).with_name('power.json').write_text(json.dumps(data, separators=(',',':'))+'\n')
