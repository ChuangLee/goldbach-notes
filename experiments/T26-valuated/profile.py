"""Exact single-pair formula at any prime-power order; Python standard library."""
import argparse
from math import inf, isqrt

from table import vp, vand


def prime_power(n):
    if n < 2:
        raise ValueError('M must be a prime power >= 2')
    p = next((t for t in range(2,isqrt(n)+1) if n%t == 0),n)
    a = vp(n,p)
    if p**a != n:
        raise ValueError('M must be a prime power')
    return p,a


def signed_coefficients(n,r,s):
    """Faddeev–LeVerrier in Z[C_n]. Multiplication by a matrix entry is a rotation."""
    k = len(r)
    if not k:
        return [1]+[0]*(n-1)
    prev = [[[int(i==j)]+[0]*(n-1) for j in range(k)] for i in range(k)]
    shifts = [[x*y%n for y in s] for x in r]
    for step in range(1,k+1):
        product = [[[0]*n for _ in range(k)] for _ in range(k)]
        for i in range(k):
            # Only the trace of the final product is needed.
            for j in ([i] if step==k else range(k)):
                cell = product[i][j]
                for h,shift in enumerate(shifts[i]):
                    old = prev[h][j]
                    rotated = old[-shift:]+old[:-shift] if shift else old
                    for t,z in enumerate(rotated):
                        cell[t] += z
        trace = [sum(product[i][i][t] for i in range(k)) for t in range(n)]
        assert all(z%step == 0 for z in trace)
        coeff = [-z//step for z in trace]
        if step == k:
            return [(-1)**k*z for z in coeff]
        for i in range(k):
            product[i][i] = [x+y for x,y in zip(product[i][i],coeff)]
        prev = product


def valuation_from_counts(c,p):
    n = len(c)
    q,d = n//p,n-n//p
    a = [c[i]-c[d+i%q] for i in range(d)]
    m = min(vp(x,p) for x in a)
    if m == inf:
        return inf
    residue = [x//p**m % p for x in a]
    order = 0
    while sum(residue) % p == 0:
        # Exact division by X-1 over F_p. Quotient coefficients are suffix sums.
        for i in range(len(residue)-2, 0, -1):
            residue[i] = (residue[i] + residue[i+1]) % p
        residue = residue[1:]
        order += 1
    return d*m+order


def unit_smith(p, r, s):
    k = len(r)
    best = vand(range(k),p)
    if vand(s,p) != best:
        if vand(r,p) != best:
            return None
        r = s
    remaining = set(r)
    costs = dict.fromkeys(r,0)
    exponents = []
    while remaining:
        x = min(remaining,key=lambda y:(costs[y],y))
        exponents.append(costs[x])
        remaining.remove(x)
        for y in remaining:
            costs[y] += p**vp(x-y,p)
    return exponents


def profile(n, rows, cols):
    p,a = prime_power(n)
    r,s = sorted(rows),sorted(cols)
    if len(r)!=len(s) or any(x<0 or x>=n for x in r+s) or len(set(r))!=len(r) or len(set(s))!=len(s):
        raise ValueError('indices must be distinct, in range, with equal sizes')
    smith = unit_smith(p,r,s)
    if smith is not None:
        return sum(smith),smith
    k = len(r)
    shift = 0
    if 2*k>n:
        r,s = [sorted(set(range(n)).difference(side)) for side in (r,s)]
        shift = (2*k-n)*a*(n-n//p)//2
    return shift+valuation_from_counts(signed_coefficients(n,r,s),p),None


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('M',type=int)
    ap.add_argument('rows')
    ap.add_argument('cols')
    args = ap.parse_args()
    sides = [() if side=='-' else tuple(map(int,side.split(','))) for side in (args.rows,args.cols)]
    omega,smith = profile(args.M,*sides)
    print(f'omega={omega}')
    if smith is not None:
        print('Smith exponents:',*smith)
