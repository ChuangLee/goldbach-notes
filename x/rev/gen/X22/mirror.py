"""X22. Error ledger for the full interval and finite algebra of reflection.

The argument needs the distribution inputs in research-mirror.md. This code
checks constants and identities only. All displayed upper bounds round up.
"""
from fractions import Fraction as Q
import argparse
import importlib.util
import json
from math import factorial, prod
from pathlib import Path

_spec = importlib.util.spec_from_file_location('x22_shell', Path(__file__).with_name('shell.py'))
sieve = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sieve)


def bounds(k=24, s=12, inv=10**6):
    """z=N^(1/k), theta=1/2-1/inv. inv is even by convention."""
    if (not all(type(v) is int for v in (k,s,inv)) or k%2 or k<8 or
            s<4 or s <= k//2-1 or inv < 10 or inv%2):
        raise ValueError('require even k>=8, s>=4 with s>k/2-1, even inv>=10')
    theta_odds = Q(inv-2,2)
    T = 2*sieve.log_interval(theta_odds*(k//2-1))[1]
    band = 2*sieve.log_interval(Q(inv,inv-2))[1]
    rho = lambda a: Q(1,factorial(a-1))
    w = Q(57,100)
    z = k*w+2*rho(k//2)
    K = (s*w+rho(s))*T
    # The same T occurs above and below, so it cancels in the ratio.
    tau = (s*w+rho(s))/(s-rho(2*s)-s*w-rho(s))
    ez = 4*rho(k//2)
    ek = 2*rho(s)*T
    eb = ek+2*rho(2*s)*T
    # D = P+C >= 0. For the band, use E on the source side, D <= Z+K.
    raw = (1+K)*(ez+ek)+band*(z+K+ez+ek)
    # F = C-tau_exact B, mean 0. |P+F| <= Z+K+tau_exact B.
    # tau_exact * u_B = u_C <= u_K. Include the missing product of means.
    err = ez+ek+tau*eb
    centered = (1+2*K)*err+band*(z+2*K+err+1)
    scale = 10**9
    def up(x):
        return -((-x*scale)//1)
    return dict(k=k, s=s, inv=inv, scale=scale,
                upper={key:up(x) for key,x in (
                    ('T',T),('Z',z),('K',K),('E',band),('tau',tau),
                    ('eps_Z',ez),('eps_K',ek),('eps_B',eb),
                    ('raw',raw),('balanced',centered))})


def profile(N, factors, k=24, s=12, inv=10**6):
    """Exact formal ledger for n = product(factors) above N^(1-1/inv).
    Each entry is (prime label, q^k>N, q<=N^theta, passes y_s, passes y_2s).
    Flags for s,2s refer to the cofactor after removing that q. Allows ties.
    Use small lists of flags, avoiding exponentiation to millionth powers.
    """
    if not factors or N<4 or N%2:
        raise ValueError('need a nonempty central factor list for even N')
    bounds(k,s,inv)
    rows = {}
    for q,large,tag,a,b in factors:
        if q in rows and rows[q] != (large,tag,a,b):
            raise ValueError('inconsistent repeated mark')
        rows[q] = large,tag,a,b
    r = min(rows)
    Z = int(rows[r][0])
    H = int(Z and rows[r][1])
    K = J = 0
    for q,(large,tag,a,b) in rows.items():
        if large and tag:
            if a>b or (q==r and not a):
                raise ValueError('violation of nesting')
            K += int(a)
            J += int(b)
    P = int(len(factors)==1)
    E = int(Z and not H and not P)
    C,B = K-H,J-K
    if E and len(factors)!=2 or (C+B and len(factors)<3) or P and (not Z or H):
        raise ValueError('impossible least factor or short product')
    return dict(P=P, Z=Z, K=K, H=H, C=C, B=B, E=E)


def power_le(a,e,b,f):
    """Compare a**e <= b**f. Exact fallback handles the equality case."""
    x,y = sieve.log_interval(a,12)
    z,w = sieve.log_interval(b,12)
    if e*y <= f*z:
        return True
    if e*x > f*w:
        return False
    return a**e <= b**f


def mark(N, factors, k=24, s=12, inv=10**6):
    """Factor list, with multiplicity. For short prefixes all reads vanish."""
    factors = sorted(factors)
    n = prod(factors)
    if (N<4 or N%2 or n>=N or
            not all(sieve.prime(q) for q in set(factors))):
        raise ValueError('need an even target and the prime factors of n<N')
    if power_le(n,inv,N,inv-1):
        bounds(k,s,inv)
        return dict.fromkeys(('P','Z','K','H','C','B','E'),0)
    rows = []
    for i,q in enumerate(factors):
        r = factors[0] if i else (factors[1] if len(factors)>1 else N)
        rows.append((q,q**k>N,power_le(q,inv,N,inv//2-1),
                     q*q*r**(2*s)>N,q*q*r**(4*s)>N))
    return profile(N,rows,k,s,inv)


def parity_pair(left, right):
    """Mass in odd, even cells. A shape coupling without the sum constraint."""
    if len(left)!=2 or len(right)!=2 or min(*left,*right)<0:
        raise ValueError('need two nonnegative pairs')
    a,b = left
    c,d = right
    return 2*(a*d+b*c)


def polarization(p, c, normalizer, density):
    """Finite identity on a list paired with its reverse, arbitrary units."""
    if not p or len(p)!=len(c):
        raise ValueError('need two nonempty lists of equal length')
    def gap(a,b):
        return (Q(normalizer)*sum(x*y for x,y in zip(a,reversed(b)))
                - Q(density)**2*sum(a)*sum(b))
    plus = [x+y for x,y in zip(p,c)]
    minus = [x-y for x,y in zip(p,c)]
    return gap(p,p)-gap(c,c),gap(plus,minus)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mark',nargs=2,type=int,metavar=('N','n'))
    args = parser.parse_args()
    if args.mark:
        N,n = args.mark
        if not 1<=n<N:
            parser.error('require 1<=n<N')
        output = mark(N,sieve.factor(n) if n>1 else [])
    else:
        output = bounds()
    print(json.dumps(output,indent=2))
