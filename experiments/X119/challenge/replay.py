"""有理数核对，标准库即可。运行 python3 -B replay.py [r ...]。"""
from fractions import Fraction as Q
from itertools import product
import json
import sys


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Q, row))
        for i in range(len(v)):
            x = v[i]
            if not x:
                continue
            if i not in pivots:
                pivots[i] = [t / x for t in v]
                break
            v = [t - x * u for t, u in zip(v, pivots[i])]
    return len(pivots)


def check(r):
    assert r >= 2
    n = r + 1
    I = range(n)
    X = list(product([-1, 1], I))
    Y = [(s, i, j) for s, i in X for j in I if i != j]
    A = [[int(i == p) for s, i in X] for p in I] + [[s for s, i in X]]
    D = [[s * ((i == p) - (i == 0)) for s, i in X] for p in range(1, n)]
    assert rank(A) + rank(D) == len(X) and rank(D) == r
    assert all(sum(x*y for x, y in zip(a, d)) == 0 for a in A for d in D)
    assert rank([[x*y for x, y in zip(a, d)] for a in A for d in D]) == len(X)-1
    pull = [[v for v in a for _ in range(r)] for a in A]
    new = [[s * (j == p) for s, i, j in Y] for p in I]
    assert rank(pull + new) == rank(A) + r

    # 取一组非坐标超平面。核的两列为 t 与 1-t。
    t = [Q(i*i, r*r) for i in I]
    H = [[Q(i == p) - (1-t[p]) * (i == 0) - t[p] * (i == r)
          for i in I] for p in range(1, r)]
    K = [[t[i] * (j == 0) + (1-t[i]) * (j == r) for j in I] for i in I]
    assert rank(H) == r - 1 and all(sum(h) == 0 for h in H)
    assert all(K[i][i] == 0 and min(K[i]) >= 0 and sum(K[i]) == 1 for i in I)
    assert all(sum(h[i] * K[i][j] for i in I) == 0 for h in H for j in I)

    # 向量目标的旧对偶与新误差，核对 g_x·s v_j 恒为正。
    V = [[Q(i == j) - Q(1, n) for j in I] for i in I]
    assert rank(V) == r
    assert all(sum(a[u]*s*V[i][k] for u, (s, i) in enumerate(X)) == 0
               for a in A for k in I)
    assert all(sum(-x*y for x, y in zip(V[i], V[j])) == Q(1,n) for s,i,j in Y)
    v0 = max(sum(c*c for c in v) for v in V)
    v1 = max(sum((x+y/r)**2 for x,y in zip(V[i], V[j])) for s,i,j in Y)
    assert (v0, v1) == (Q(r,n), Q(r-1,r))

    # 旧双份成本 (2,0)、(0,2)、(1,1) 的消去。解释为分离证据。
    F = [[s * ((z == i) - (z == (i+1) % n)) for t,z in X] for s,i in X]
    assert all(sum(row) == 0 for row in F)
    assert all(sum(col) == 0 for col in zip(*F))
    assert all(sum(x*y for x,y in zip(a, col)) == 0 for a in A for col in zip(*F))
    assert sum(abs(x) for row in F for x in row) == sum(x*x for row in F for x in row) > 0
    L = [[-((z-j-1) % n) for z in I] for j in I]
    C = [[L[j][i] - Q(1,2) for j in I] for i in I]
    costs = []
    for u, (s,i,j) in enumerate(Y):
        for w, (t,z) in enumerate(X):
            # 每项一次新读数乘一个旧列指示的线性组合。
            b = sum(new[p][u] * (L[p][z] - C[i][p]) for p in I) / r
            costs.append(abs(F[u//r][w] - b))
    gain_bound = max(costs)
    assert gain_bound == 1-Q(1,2*r)
    return dict(r=r, old_rows=len(X), refined_rows=len(Y), top_failure_rank=r,
                lower_generated_rank=len(X)-1, tested_common_kernel_rank=rank(H),
                vector_old_squared=str(v0), vector_new_squared_upper=str(v1),
                two_copies_old=1, two_copies_new_upper=str(gain_bound))


if __name__ == "__main__":
    print(json.dumps([check(int(v)) for v in (sys.argv[1:] or [2, 3])], indent=2))
