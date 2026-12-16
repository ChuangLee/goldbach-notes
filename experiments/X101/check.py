"""Reproduce the separations used in the X101 prior-art audit. Python 3.11."""
import json
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial
from functools import reduce
from operator import xor
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "X97"))
from tables import solve

def tensor(a, b, width):
    return sum((b << (i * width)) for i in range(a.bit_length()) if a >> i & 1)

def odd(a, x):
    return (a & x).bit_count() % 2

def mixed():
    # Each axis uses all nine positions once.  Drop the leading 1; target is then 0.
    p = [(a, b) for a in range(1, 4) for b in range(1, 4)]
    left = [a | (b << 2) for a, b in p]
    right = [tensor(a, b, 2) for a, b in p]
    # Reattach the leading 1 by using bit 4. All pure terms together must give s x s.
    def contract(U, V):
        return reduce(xor, (tensor(16 | x, 16 | y, 5) for x, y in zip(U, V)))
    target = tensor(16, 16, 5)
    assert contract(left, right) == target
    result = dict(target=target, mixed=contract(left, right), axes=[])
    for U in (left, right):
        assert len(set(U)) == 9 and 0 not in U
        assert contract(U, U) != target
        bad = next((a,b) for a,b in combinations(range(4),2)
                   if sum((u >> a & 1)*(u >> b & 1) for u in U) % 2)
        three = next(row for row in combinations(U,3) if reduce(xor,row)==0)
        # Every contraction of a hypothetical M-term representation must retain
        # at least three terms. Test even and odd M below nine (multiplicity allowed).
        counts = []
        for m in range(1, 9):
            possible = 0
            masks = [tuple(1-odd(i,x) for i in range(16)) for x in U]
            for idx in combinations_with_replacement(range(9), m):
                possible += all(sum(masks[i][j] for i in idx) >= 3 for j in range(16))
            counts.append([m, comb(m+8,8), possible])
            if m%2: assert possible == 0
        result['axes'].append(dict(columns=U,three=three,odd_row_pair=bad,
                                   self_tensor=contract(U,U),projections=counts))
    # All columns have target bit 1, so every expression has odd size.
    result['minimum'] = 9
    return result

def aligned():
    # Punctured 3-space. Fix axis 1, exhaust every permutation of axis 2.
    U = tuple(range(1,8))
    good = 0
    for p in permutations(U):
        mixed_ok = reduce(xor, (tensor(8|a,8|b,4) for a,b in zip(U,p))) == tensor(8,8,4)
        y = (0,) + p
        linear = all(y[a ^ b] == y[a] ^ y[b] for a,b in combinations(U,2))
        assert mixed_ok == linear
        good += mixed_ok
    assert good == (8-1)*(8-2)*(8-4)
    return dict(total=factorial(7), valid=good, valid_iff_linear=True)

def coverage():
    # Ternary trees, three terminal addresses. Independent DP upper bound.
    top = [0,1,1,1]
    rows = []
    for t in range(1, 6):
        top = [max(sum(top[c] for c in v)
                   for v in product(range(b+1), repeat=3) if sum(v) == 2*b)
               for b in range(4)]
        expected = 3*2**t-3
        assert top[2] == 2**(t+1)-1 and top[3] == expected
        P, Q = [], []
        for x in product(range(3), repeat=t):
            live = set(range(3))-set(x)
            if not live: continue
            # The other two letters have opposite signs on every active line.
            signs = {a: (-1)**sum(r == (a+1)%3 for r in x) for a in live}
            for y in product((-1,1),repeat=3):
                for bag,sign in ((P,1),(Q,-1)):
                    if all(y[a] == sign*signs[a] for a in live):
                        bag.extend([list(x+y)] * 2**(len(live)-1))
        assert len(P) == len(Q) == 4*expected
        got = solve(P, Q, t+1)
        F = Fraction(got['curve'][-1]['fixed'])
        A = Fraction(got['curve'][-1]['adaptive'])
        assert (got['first'], F, A) == (t+1, Fraction(2**t,expected), 1)
        rows.append(dict(t=t,coverage=top,rows=len(P),F=str(F),A=str(A),gain=str(A/F)))
    return rows

def dual():
    # Independent check of the old moment dual. Every coordinate is symmetric.
    # For t=d, the dual attaining measure has mass proportional to
    # (-1)^j (1-j/r).  The constraints only depend on the number of fixed ones.
    rows = []
    for d in range(2,17):
        r=d//2+1
        h=[(-1)**j * (r-j) for j in range(d+1)]
        for left in range(d-1):
            for ones in range(left+1):
                assert not sum(comb(d-left,j)*h[j+ones] for j in range(d-left+1))
        total=sum(comb(d,j)*abs(h[j]) for j in range(d+1))
        assert total == r*comb(d,d//2)
        # The primal polynomial has residual sign (-1)^j sign(r-j) except at j=r.
        # Interpolate the omitted sign by killing the top Walsh character.
        C=total//r
        sign=[(v>0)-(v<0) for v in h]
        sign[r]=Fraction(C-sum(comb(d,j)*(-1)**j*sign[j] for j in range(d+1)),
                         comb(d,r)*(-1)**r)
        assert abs(sign[r])<=1
        poly=[(C if j==0 else 0)-v for j,v in enumerate(sign)]
        for _ in range(d-1):
            poly=[a-b for a,b in zip(poly,poly[1:])]
        assert not any(poly)
        rows.append(dict(d=d,C=C,point_gap=str(Fraction(2,C)),error=str(Fraction(1,C)),
                         fixed_binary_ratio=str(Fraction(2**d,C)),tal_two_levels=d+2))
    return rows

if __name__ == '__main__':
    data=dict(mixed=mixed(),permutations=aligned(),dual=dual(),terminals=coverage())
    print(json.dumps(data,ensure_ascii=False,indent=2))
