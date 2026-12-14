"""M63. Standard-library verifier for one exact minimal Goldbach partition.

No external data, random bases, factoring package, or primality oracle.
All integer checks remain active under python -O. The PARI vectors are data,
never GP source. A different ECPP certificate need not use the same leaf.
"""
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ValueError(message)


def trial(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def check_leaf(q, leaf):
    """Prove the small end by complete factorization of p-1 and Lucas' criterion."""
    known = set()
    for p, a, factors in reversed(leaf):
        require(type(p) is type(a) is int and 1 < a < p, 'leaf generator')
        require(pow(a, p-1, p) == 1, 'Fermat condition at leaf')
        remainder = p-1
        for r in factors:
            require(type(r) is int and r >= 2 and remainder % r == 0, 'leaf divisor')
            require(r in known or (r < 10000 and trial(r)), 'uncertified leaf factor')
            require(gcd(pow(a, (p-1)//r, p)-1, p) == 1, 'leaf order')
            while remainder % r == 0:
                remainder //= r
        require(remainder == 1, 'partial factorization at leaf')
        known.add(p)
    require(q in known or (2 <= q < 10000 and trial(q)), 'missing leaf')


def mul(k, point, a, n):
    """Jacobian double and mixed add. Final Z is a multiple of all earlier Z's.
    Its invertibility checks all denominators modulo every prime dividing n.
    Both scalar multiplications requested here stay away from infinity.
    """
    require(k > 0, 'zero scalar')
    u, v = point
    x, y, z = u, v, 1
    for bit in bin(k)[3:]:
        yy = y*y % n
        zz = z*z % n
        t = 4*x*yy % n
        slope = (3*x*x + a*(zz*zz % n)) % n
        z = 2*y*z % n
        x = (slope*slope - 2*t) % n
        y = (slope*(t-x) - 8*yy*yy) % n
        if bit == '1':
            zz = z*z % n
            h = (u*zz - x) % n
            d = (v*(z*zz % n) - y) % n
            hh = h*h % n
            hhh = h*hh % n
            t = x*hh % n
            z = z*h % n
            x = (d*d - hhh - 2*t) % n
            y = (d*(t-x) - y*hhh) % n
    inv = pow(z, -1, n)
    inv2 = inv*inv % n
    return x*inv2 % n, y*(inv*inv2 % n) % n


def check_curve(n, trace, cofactor, a, point, q):
    """Atkin-Morain step using a point of order q over every residue field."""
    x, y = point
    require(all(type(j) is int for j in (n, trace, cofactor, a, x, y, q)), 'curve types')
    require(n > q > 1 and gcd(6, n) == 1 and trace*trace < 4*n, 'trace or modulus')
    require(cofactor > 0 and n+1-trace == cofactor*q, 'broken recursion')
    # A slightly stronger, integer-only form of q > (n^(1/4) + 1)^2.
    require(q > (isqrt(isqrt(n))+2)**2, 'order too small')
    a %= n
    point = x % n, y % n
    b = (y*y - (x*x % n + a)*x) % n
    require(gcd(4*pow(a, 3, n) + 27*b*b, n) == 1, 'singular reduction')
    u, v = mul(cofactor, point, a, n)
    require((v*v - u*(u*u % n + a) - b) % n == 0, 'point off curve')
    require(mul(q-1, (u, v), a, n) == (u, -v % n), 'wrong point order')


def certify(number, cert, leaf):
    require(bool(cert) and cert[0][0] == number, 'wrong complement')
    n, t, s, _, _ = cert[-1]
    require(s > 0, 'last cofactor')
    q = end = (n + 1 - t)//s
    check_leaf(q, leaf)
    for i in range(len(cert)-1, -1, -1):
        try:
            check_curve(*cert[i], q)
        except ValueError as error:
            raise ValueError(f'check failed in ECPP row {i+1}, {error}') from error
        q = cert[i][0]
    return end


def check_minimum(n, p, row):
    """Independently enumerate the short prefix, stopping exactly before p."""
    sieve = bytearray([1])*(p+1)
    for j in range(2, isqrt(p)+1):
        if sieve[j]:
            sieve[j*j::j] = bytes((p-j*j)//j+1)
    primes = [j for j in range(2, p) if sieve[j]]
    small = prod(r for r in primes if r <= 2162)
    counts = 0
    fermat = []
    digest = sha256()
    for r in primes:
        b = n-r
        f = gcd(b, small)
        if 1 < f < b:
            counts += 1
        else:
            residue = pow(2, b-1, b)
            require(gcd(2, b) == 1 and residue != 1, f'no rejection at {r}')
            fermat.append(r)
            digest.update((hex(residue)+'\n').encode())
    require(primes[-1] == row['last'] and len(primes) == row['primes'], 'prefix size')
    require(counts == row['factored'] and fermat == row['fermat'], 'prefix rows')
    require(digest.hexdigest() == row['digest'], 'prefix residues')
    return counts, len(fermat)


def verify(folder=HERE, prefix=True):
    def read(file):
        return json.loads((folder/file).read_text())
    row = read('single.json')
    n = int(row['N'], 16)
    p = row['first']
    require(n == int(read('boundary.json')['blank']['N00'], 16), 'wrong N')
    require(n % 4 == 0 and p == 71293 and trial(p) and p <= n-p, 'small prime')
    pair = read('pair.json')
    require((pair['N'],pair['p'],pair['q'],pair['first']) == (str(n),p,str(n-p),p), 'decimal export')
    cert = read('complement.json')
    leaf = read('leaf.json')
    end = certify(n-p, cert, leaf)
    print(f'{len(str(n))} digits, p={p}, complement prime, {len(cert)} ECPP steps, leaf {end}',flush=True)
    if prefix:
        factors, fermat = check_minimum(n, p, row)
        print(f'{factors} proper gcds + {fermat} Fermat witnesses. Least prime summand = {p}.')


if __name__ == '__main__':
    verify(prefix='--pair-only' not in sys.argv)
