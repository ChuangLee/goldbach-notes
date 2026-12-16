#!/usr/bin/env python3
"""Exact finite identities and premise-removal checks. No external libraries."""
import math
import itertools
import json
from fractions import Fraction as Q


def det(a):
    if not a:
        return 1
    sign, prod = 1, 1
    b = [list(map(Q, row)) for row in a]
    for i in range(len(a)):
        pivot = next((k for k in range(i, len(a)) if b[k][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            b[i], b[pivot] = b[pivot], b[i]
            sign *= -1
        prod *= b[i][i]
        for k in range(i + 1, len(a)):
            r = b[k][i] / b[i][i]
            for j in range(i, len(a)):
                b[k][j] -= r * b[i][j]
    val = prod * sign
    assert val.denominator == 1
    return int(val)


def gram(a):
    return [[sum(x * y for x, y in zip(i, j)) for j in a] for i in a]


def eval_row(point, n0):
    a, b = point
    return [(-a) ** i * b ** (n0-i) for i in range(n0+1)]


def kernel(rows, n0):
    f = [1]
    for a, b in rows:
        tmp = [0] * (1 + len(f))
        for i, c in enumerate(f):
            tmp[i] += a * c
            tmp[i+1] += b * c
        f = tmp
    width = n0+1-len(rows)
    return [[0]*i+f+[0]*(width-1-i) for i in range(width)]


def check_push(rows, n0):
    A = [eval_row(x, n0) for x in rows]
    K = kernel(rows, n0)
    assert all(sum(u*v for u,v in zip(p,k)) == 0 for p in A for k in K)
    D = math.prod(abs(a*d-b*c) for (a,b),(c,d) in itertools.combinations(rows,2))
    assert D > 0
    g = 0
    for cols in itertools.combinations(range(n0+1), len(rows)):
        g = math.gcd(g, det([[row[j] for j in cols] for row in A]))
    assert g == D
    assert det(gram(A)) == D*D*det(gram(K))
    i = len(rows)
    a,b = rows[-1]
    W2 = Q(det(gram(A)), det(gram(A[:-1])))
    Di = math.prod(abs(a*d-b*c) for c,d in rows[:-1])
    lo = Q(max(abs(a),b)**(n0+1-i) * Di,
           math.prod(2*max(abs(c),d) for c,d in rows[:-1]))
    assert lo*lo <= W2 <= (n0+1)*max(abs(a),b)**(2*n0)
    return D


def primitive(R):
    return [(a,b) for b in range(1,R+1) for a in range(-R,R+1)
            if math.gcd(a,b)==1]


def finite_boxes():
    cases = []
    for n0, R, k in ((2,2,3), (3,2,3), (4,3,2)):
        pts = primitive(R)
        count, peak = 0, 0
        for j in range(1,k+1):
            for rows in itertools.combinations(pts,j):
                peak = max(peak, check_push(rows, n0))
                count += 1
        cases.append(dict(power=n0,height=R,tuples=count,max_index=peak))
    # Complete image enumeration on an unseen non-axis, nonunit-step set.
    return dict(boxes=cases,holdouts=[
        holdout([(1,2),(-2,3),(4,7)],4,7),
        holdout([(1,1),(-1,2)],3,9)])


def holdout(rows,n0,m):
    D = check_push(rows,n0)
    A = [eval_row(x,n0) for x in rows]
    images = {}
    for c in itertools.product(range(m),repeat=n0+1):
        vals = tuple(b**2*sum(x*y for x,y in zip(v,c))
                     for (a,b),v in zip(rows,A))
        images[vals] = images.get(vals,0)+1
    predicted_steps = []
    for i,(a,b) in enumerate(rows):
        step = b*b*math.prod(abs(a*d-b*c) for c,d in rows[:i])
        seen = {}
        for v in images:
            assert v[i]%step == seen.setdefault(v[:i],v[i]%step)
        predicted_steps.append(step)
    return dict(rows=rows,step=predicted_steps,
                index=D,assignments=m**(n0+1),images=len(images),
                max_fiber=max(images.values()))


def marks(f,m,pt):
    a,b = pt
    d = len(f)-1
    return (a+b*m, sum(v*u for v,u in zip(f,eval_row(pt,d))))


def witness():
    f, m = [1,4,2,1], 31
    plus, minus = marks(f,m,(1,2)), marks(f,m,(-1,-2))
    assert plus[0]*minus[0]<0
    assert all(abs(x*y)==x*x for x,y in zip(plus,minus))
    infinity = marks(f,m,(1,0))
    assert infinity == (1,-1)
    zero_multiple = marks([-m,1],m,(-m,1))
    assert zero_multiple == (0,0)
    # Even with k=0 and positive rational value, a zero norm can be forced.
    poly = [-m,1-m,1]
    zero = marks(poly,m,(1,1))
    assert zero == (m+1,0)
    assert sum(val*m**i for i,val in enumerate(poly)) == 0
    # If primitivity is omitted, a representation may be proportional.
    x, y = marks(f,m,(1,2)),marks(f,m,(4,8))
    assert all(math.isqrt(abs(a*b))**2 == abs(a*b) for a,b in zip(x,y))
    # Progression gcd must be stripped before counting multiples.
    vals = [12+18*k for k in range(9)]
    assert all(v%6 == 0 for v in vals)
    return dict(opposite_abs=[plus,minus],infinity=infinity,nonprimitive=[x,y],
                k_zero_norm_zero=zero,gcd6=vals)


def cluster():
    # e=3, d=5, valuation sets with exactly three supported marks.
    z = [2*3*5,2*3*7,2*5*11,3*7*11,5*7*11]
    d,e = len(z),3
    assert all(math.prod(math.gcd(a,b) for b in z)>=a**e for a in z)
    assert any(abs(a-b)**d>=min(z)**e for a,b in itertools.combinations(z,2))
    # Membership rank drops for a cycle of 4 blocks, e=2.
    z = [2*3,3*5,5*7,7*2]
    assert z[0]*z[2] == z[1]*z[3]
    assert any(abs(a-b)**4 >= min(z)**2 for a,b in itertools.combinations(z,2))
    return dict(cycle=z,null_vector=[1,-1,1,-1])


if __name__ == '__main__':
    print(json.dumps(dict(primitive=finite_boxes(),premises=witness(),
                          compact_marks=cluster()),indent=2,sort_keys=True))
