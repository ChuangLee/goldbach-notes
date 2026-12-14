"""Rational bounds and marked products for X22. No primality test on N-n."""
from fractions import Fraction as Q
import argparse
from math import factorial, isqrt, prod
import json


def log_interval(x, n=32):
    """Factor out powers of two before the atanh series."""
    x = Q(x)
    if x < 1:
        raise ValueError('log input below 1')
    def part(y):
        t = (y-1)/(y+1)
        low = 2*sum(t**(2*i+1)/(2*i+1) for i in range(n))
        return low, low + 2*t**(2*n+1)/((2*n+1)*(1-t*t))
    shift = 0
    while x >= 2:
        x /= 2
        shift += 1
    return tuple(a+shift*b for a,b in zip(part(x),part(Q(2))))


def budget(ratio=Q(99,100)):
    """All lower/upper endpoints rounded outward in units 10^-6."""
    ratio = Q(ratio)
    if not 0 <= ratio <= 1:
        raise ValueError('need ratio in [0,1]')
    scale = 10**6
    def down(x):
        return x*scale//1
    def up(x):
        return -down(-x)
    # rho(k) <= rho(k-1)/k, rho(2) = 1 - log 2
    rho5 = (1-log_interval(2)[0])/60
    rho11 = Q(1,factorial(11))
    assert 2*rho5 < Q(1024,100000)
    assert log_interval(Q(100,57))[1] < Q(57,100)
    C = Q(89,25)
    lower = 4*log_interval(3)[0]
    missed = 16*log_interval(Q(100,99))[1]
    T0,T1 = (2*x for x in log_interval(297))
    a,b,e = Q(2994,1000),Q(3426,1000),Q(1024,100000)
    assert 3-rho5 > a and 6*Q(57,100)+rho5 < b
    buffer = 6 - rho11 - b
    assert buffer > 0
    # Relative mass per slot in the outer shell is at least this constant.
    base = 1-(e+2*rho11)/buffer
    loss = 1-ratio*base
    J = lower-missed-C
    debt = J-e*T1
    max_core = b*T1-C  # used at the worst endpoint H=C, NOT for every H
    def margin(r):
        return debt-(1-r)*max_core
    assert a*T0>C
    defect = 1-debt/max_core
    # For equal-q or grouped comparisons use concavity of H(K-H)/(K+H/5).
    paired = J-Q(1,5)*C*max_core/(b*T1+C/5)-Q(6,5)*e*C/a
    # For p-side sieve depth 8, Z_C/U_C - Z_B/U_B above 0.001 Z_B/U_B
    # is the only uncontrolled composite-composite term.
    rho7 = Q(1,factorial(7))
    rough16 = Q(16)*Q(57,100)+2*rho7
    zmax = rough16-base
    via_composites = base - 4*rho7 - zmax/1000
    assert via_composites > Q(985,1000)
    return dict(scale=scale, ratio=str(ratio), T_upper=up(T1),
                core_mass_lower=down(a*T0-C), buffer_mass_lower=down(buffer*T0),
                envelope_upper=up(b*T1), lost_upper=up(e*T1), debt_lower=down(debt),
                buffer_accuracy_lower=down(base), core_accuracy_lower=down(1-loss),
                goldbach_lower=down(margin(1-loss)),
                via_985_lower=down(margin(Q(985,1000))),
                sparse_core_upper=up(defect), sparse_ratio_upper=up(defect/base),
                paired_lower=down(paired), composite_accuracy_lower=down(via_composites),
                composite_margin_lower=down(margin(via_composites)),
                sparse_composite_ratio_lower=down(1+(base-defect-4*rho7)/zmax),
                forced_layer_lower=down((via_composites-defect)/14))


def prime(n):
    return n >= 2 and all(n%d for d in range(2,isqrt(n)+1))


def factor(n):
    if n < 2:
        raise ValueError('product must be >=2')
    out = []
    d = 2
    while d*d <= n:
        while n%d == 0:
            out.append(d)
            n //= d
        d = 3 if d == 2 else d+2
    if n > 1:
        out.append(n)
    return out


def marks(N, factors):
    """Exact inequalities; distinct q counted once even at repeated primes."""
    n = prod(factors)
    if (N < 4 or N%2 or not (N < 4*n <= 3*N)
            or not factors or not all(prime(p) for p in set(factors))):
        raise ValueError('need an even target and the prime factors of a central product')
    r = min(factors)
    ans = dict(H=[],C=[],B=[],outside=[])
    for q in sorted(set(factors)):
        if q**8 <= N or q**200 > N**99:
            continue
        if q == r:
            key = 'H'
        elif q*q*r**12 > N:
            key = 'C'
        elif q*q*r**24 > N:
            key = 'B'
        else:
            key = 'outside'
        ans[key].append(q)
    return ans


def composite_pair(N, n):
    """Each label counts a different q. Only rough composite partners survive."""
    row = marks(N,factor(n))
    w = N-n
    right = factor(w) if w>=2 else []
    keep = len(right)>=2 and right[0]**16>N
    return dict(C=len(row['C']), B=len(row['B']), V=int(keep),
                marked=[len(row[k])*int(keep) for k in ('C','B')])


def compare(rows):
    """Rows are exact normalized [U_H,U_C,U_B,P_H,P_C,P_B] in a common unit."""
    if not rows or any(len(row)!=6 for row in rows):
        raise ValueError('empty or incomplete table')
    rows = [[Q(str(v)) for v in row] for row in rows]
    if any(v<0 for row in rows for v in row):
        raise ValueError('negative mass')
    h,c,b,x,y,z = (sum(col) for col in zip(*rows))
    if min(h,c,b,z)<=0:
        raise ValueError('missing reference or outer-shell mass')
    excess = Q(0)
    for H,C,B,X,Y,Z in rows:
        if not H+C:
            if X+Y:
                raise ValueError('positive mass in empty block')
            continue
        excess += max(0, C*X-Q(6,5)*H*Y)/(C+Q(6,5)*H)
    return dict(core_over_buffer=str(y*b/(z*c)), H_excess=str(x-h),
                C_deficit=str(c-y), K6_bias=str(x+y-h-c),
                positive_pair_excess=str(excess))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    cmd = p.add_mutually_exclusive_group()
    cmd.add_argument('--mark', nargs=2, type=int, metavar=('N','n'))
    cmd.add_argument('--pair', nargs=2, type=int, metavar=('N','n'))
    cmd.add_argument('--compare', type=argparse.FileType('r'))
    cmd.add_argument('--ratio',type=Q,default=Q(99,100))
    args = p.parse_args()
    if args.mark:
        N,n = args.mark
        out = marks(N,factor(n))
    elif args.pair:
        out = composite_pair(*args.pair)
    elif args.compare:
        out = compare(json.load(args.compare))
    else:
        out = budget(args.ratio)
    print(json.dumps(out,indent=2))
