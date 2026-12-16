#!/usr/bin/env python3
"""Check root-tree cutoffs, covariance and the one-slope construction exactly."""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import json


def vp(n,p):
    if not n:
        return None
    z = 0
    while n%p == 0:
        z += 1
        n //= p
    return z


def dist(a,b,p):
    return Q(vp(abs(a-b),p) if a != b else 1000000)


def invert(A):
    n = len(A)
    a = [r[:] + [Q(j==i) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        k = next(k for k in range(i,n) if a[k][i])
        a[k],a[i] = a[i],a[k]
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[n:] for row in a]


def test_tree(marks, roots, p):
    roots = [r for r in roots if max(dist(r,i,p) for i in marks) > 0]
    if not roots:
        return 'none'
    for i in marks:
        stops = sorted(set(dist(i,k,p) for k in roots+marks if k!=i))
        for s in stops:
            left = sum(min(s,dist(i,z,p)) for z in roots)
            right = sum(min(s,dist(i,z,p)) for z in marks)
            if left > right:
                return 'overloaded'
    cuts = {}
    fs = False
    for r in roots:
        h = max(dist(r,i,p) for i in marks)
        goal = sum(dist(r,i,p) for i in marks)
        while True:
            val = sum(min(h,dist(r,t,p)) for t in roots)
            assert val <= goal
            if val == goal:
                break
            rr = [dist(r,z,p) for z in roots if dist(r,z,p)>h]
            h = min(min(rr), h + (goal-val)/len(rr))
        fs |= h.denominator>1
        idx = next((t for t in cuts if dist(t,r,p)>=h and cuts[t][0]==h),None)
        if idx is None:
            cuts[r]=[h,1]
        else:
            cuts[idx][1]+=1
    s = [[min(cuts[a][0],cuts[b][0],dist(a,b,p)) for b in cuts] for a in cuts]
    w = [[dist(a,b,p) for b in cuts] for a in marks]
    for j in range(len(cuts)):
        assert sum(s[j][k]*cuts[b][1] for k,b in enumerate(cuts)) == sum(row[j] for row in w)
    inv=invert(s)
    def entry(i,j):
        return sum(w[i][a]*inv[a][b]*w[j][b] for a in range(len(s)) for b in range(len(s)))
    for i,m in enumerate(marks):
        assert sum(entry(i,j) for j in range(len(marks)))==sum(dist(m,r,p) for r in roots)
        assert all(entry(i,j)<=dist(m,marks[j],p) for j in range(len(marks)) if i!=j)
    return 'fractional' if fs else 'integer'


def slope(z,p,e):
    v = [Q(vp(a,p)) for a in z]
    n = len(z)
    vals = sorted(v)
    h = max([Q(0)]+[Q(sum(vals[:n-j]))/(e-j) for j in range(e)
                  if vals[n-j-1] <= Q(sum(vals[:n-j]))/(e-j) <= (vals[n-j] if j else sum(vals))])
    assert sum(min(h,b) for b in vals) == e*h
    u = [min(h,b) for b in v]
    r = [b-min(h,b) for b in v]
    E = [[Q(0)]*n for _ in v]
    for i,a in enumerate(v):
        if a<=h:
            continue
        deficit = e*a-sum(min(a,b) for b in v)
        J = [j for j,b in enumerate(v) if a==b]
        ds = sorted(dist(z[i],z[j],p)-a for j in J)
        s = Q(0)
        while deficit:
            d = min(ds[0]-s,deficit/len(ds))
            s += d
            deficit -= len(ds)*d
            ds = [t for t in ds if t>s]
        for j in J:
            E[i][j] = min(s,dist(z[i],z[j],p)-a)
    assert all(E[i][j]==E[j][i] for i,j in combinations(range(n),2))
    G = [[(u[i]*u[j]/h if h else 0)+min(r[i],r[j])+E[i][j] for i in range(n)] for j in range(n)]
    assert [sum(row) for row in G] == [e*a for a in v]
    assert all(G[i][j]<=dist(z[i],z[j],p) for i,j in combinations(range(n),2))
    return 'zero' if not h else ('fractional' if h.denominator>1 else 'integer')


def run():
    tree = Counter()
    slopes = Counter()
    for p in (2,3):
        for marks in combinations(range(1,9),3):
            for roots in combinations([a for a in range(1,10) if a not in marks],3):
                tree[test_tree(list(marks),list(roots),p)] += 1
        for z in combinations([1,2,3,4,6,8,9,12,16,18,24,27,32],4):
            for e in (1,2,3):
                slopes[slope(z,p,e)] += 1
    # Two marks in a ramified cluster. The tree capacity hypothesis fails.
    assert test_tree([0,12,1,3],[2,6,10,14],2) == 'overloaded'
    # Three nearby marks, two nearby roots, cutoff 3/2.
    assert test_tree([0,4,8],[2,6],2) == 'fractional'
    # Two-column supports saturate (D1) at two columns if both have mark p.
    return dict(tree=tree,one_slope=slopes,
                fractional_cut=dict(p=2,marks=[0,4,8],roots=[2,6],cut='3/2'),
                overload=dict(p=2,marks=[0,12,1,3],roots=[2,6,10,14]),
                sharp_D1=dict(mark_locations=[0,7],absolute_values=[7,7],vector=[1,-1]))


if __name__ == '__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
