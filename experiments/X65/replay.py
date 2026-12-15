#!/usr/bin/env python3
"""Exact finite checks of X65. Python standard library only."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import factorial
from collections import Counter
import json


def ghost(augment, kernel):
    # X0,X1,Y0,Y1 take both values with equal probability.
    # Rows use rho=t_+, columns use 0-1 indicators, no outer absolute on the kernel.
    # All kernels tested here are nonnegative, so this row error is linear in g.
    raw = signed = F(0)
    for x0, x1, y0, y1 in product(range(2), repeat=4):
        z = ((x0, x1), (y0, y1))
        differences = []
        for g in product((0, 1), repeat=(4 if augment else 2)):
            differences.append(tuple(sum(
                (kernel[z[0][i]][z[a][1-i]] - kernel[z[1][i]][z[a][1-i]]) * g[2*a+1-i]
                for a in range(2 if augment else 1)) for i in range(2)))
        raw += F(max(abs(a+b) for a, b in differences), 16)
        for s,t in product((-1,1), repeat=2):
            signed += F(max(abs(s*a+t*b) for a,b in differences), 64)
    return raw, signed


def l_inf(x):
    return max(abs(a) for a in x)


def cover_box(points, half, r):
    # A finite union of closed squares covers a nondegenerate closed box iff
    # it covers each open grid cell cut out by all of their vertical and horizontal sides.
    tests = []
    for k,h in enumerate(half):
        coords = {-h,h}
        for z in points:
            coords.update(t for t in (z[k]-r,z[k]+r) if -h < t < h)
        coords = sorted(coords)
        tests.append([(a+b)/2 for a,b in zip(coords,coords[1:])])
    return all(any(l_inf(tuple(a-b for a,b in zip(x,z))) <= r for z in points)
               for x in product(*tests))


def distance_to_finite(points, half):
    # The order of moving sides changes only at box sides or at a collision
    # between the right side of one square and the left side of another.
    cases = {F(0)}
    for k,h in enumerate(half):
        coords = {z[k] for z in points}
        cases.update(abs(t-s*h) for t in coords for s in (1,-1))
        cases.update(abs(t-u)/2 for t,u in product(coords, repeat=2))
    return next(r for r in sorted(cases) if cover_box(points,half,r))


def example(directions):
    # U,V have mass 1/2 apiece. U labels are signed coordinate vectors with multiplicities.
    # Each i in directions names one of the two axes.
    n = len(directions)
    states = [None] + [(i,s) for i in directions for s in (-1,1)]
    weights = [F(1,2)] + [F(1,4*n)]*(2*n)
    half = tuple(F(directions.count(k),4*n) for k in (0,1))
    actions = tuple(product((0,1), repeat=n))
    # Realized original sets are boxes since for each coordinate both signs
    # and arbitrary fractions of their U-atoms are available. V is taken in full.
    avg_raw = avg_conv = avg_mean = total = F(0)
    strict = 0
    first = None
    for seq in combinations_with_replacement(range(len(states)),n):
        prob = F(factorial(n))
        for label,count in Counter(seq).items():
            prob *= weights[label]**count / factorial(count)
        total += prob
        rows = [states[i] for i in seq]
        nv = rows.count(None)
        empirical = set()
        for I,J in product(actions,repeat=2):
            coords = [0,0]
            for a,b in product(range(n),repeat=2):
                if a==b or not I[a] or not J[b] or (rows[a] is None)==(rows[b] is None):
                    continue
                axis,sign = rows[a] if rows[a] is not None else rows[b]
                coords[axis] += sign
            empirical.add(tuple(F(t,n*n) for t in coords))
        # In this family the empirical convex hull is also a box, since
        # each corner is realized by taking I=J with V and one sign per axis.
        lo = tuple(min(z[k] for z in empirical) for k in (0,1))
        hi = tuple(max(z[k] for z in empirical) for k in (0,1))
        assert set(product(*zip(lo,hi))) <= empirical
        for k in (0,1):
            assert hi[k] == F(2*nv*rows.count((k,1)),n*n)
            assert lo[k] == -F(2*nv*rows.count((k,-1)),n*n)
        conv = max(max(abs(lo[k]+half[k]),abs(hi[k]-half[k])) for k in (0,1))
        sample_to_pop = max([F(0)] + [abs(z[k])-half[k] for z in empirical for k in (0,1)])
        raw = max(sample_to_pop,distance_to_finite(empirical,half))
        mean = F(nv,n*n)*max(abs(rows.count((k,1))-rows.count((k,-1))) for k in (0,1))
        assert raw >= conv >= mean
        if raw > conv:
            strict += 1
            if first is None:
                first = dict(seq=seq, conv=conv, raw=raw)
        avg_conv += prob*conv
        avg_raw += prob*raw
        avg_mean += prob*mean
    assert total == 1
    rademacher = sum(F(max(abs(sum(s[i] for i in range(n) if directions[i]==k))
                              for k in (0,1)),2**n)
                     for s in product((-1,1), repeat=n))
    assert avg_raw >= avg_conv >= avg_mean >= rademacher/(16*n)
    return dict(n=n,directions=directions,pop_half=half,exact_E_H=avg_conv,
                exact_E_unconvex=avg_raw,exact_E_half_difference=avg_mean,
                R_of_input=rademacher,claimed_lower=rademacher/(16*n),
                strict_histograms=strict,first_strict=first)


def unconvex_gap():
    # W=1. For n=2,3 the actual sample set has a gap in the affine normalization n(n-1).
    # Convexification fills the entire interval [0,1]. The statement with sample n^2
    # alone would obscure this example at small n because of the diagonal.
    n=3
    actions = tuple(product((0,1),repeat=n))
    points = sorted({F(sum(I[i]*J[j] for i,j in product(range(n),repeat=2) if i!=j),n*(n-1))
                     for I,J in product(actions, repeat=2)})
    convex = max(points[0],1-points[-1])
    raw = max(convex,max(b-a for a,b in zip(points,points[1:]))/2)
    assert convex == 0 < raw and points[-1]*F(n-1,n)==1-F(1,n)
    return dict(corrected_normalization=n*(n-1),points=points,convex=convex,actual=raw,
                ordinary_diagonal_loss=F(1,n))


if __name__=="__main__":
    eq = ((1,0),(0,1))
    bad = ghost(False,eq)
    good = ghost(True,eq)
    assert bad == (F(1),F(7,8)) and good[0] == good[1]
    all_kernels = [((a,b),(c,d)) for a,b,c,d in product(range(3),repeat=4)]
    assert all((lambda ab:ab[0]==ab[1])(ghost(True,k)) for k in all_kernels)
    report = dict(original=example((0,1)),remove_column_augmentation=bad,
                  augmented=good,all_augmented_kernels=len(all_kernels),
                  changed_if_omitted=sum(a!=b for a,b in (ghost(False,k) for k in all_kernels)),
                  unseen_transfer=example((0,0,1)),actual_and_convex=unconvex_gap())
    print(json.dumps(report,indent=2,sort_keys=True,default=str))
