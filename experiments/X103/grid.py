"""Exact rational Hermitian certificates for the row + column observation space."""
from fractions import Fraction as F
from itertools import product
import json

# Coordinates: M00, M11, M22, Re/Im M10, Re/Im M20, Re/Im M12.
def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y))


def pure(x, y):
    return 1, x*x + y*y, 0, x, y, 0, 0, 0, 0


def new_row(c, k):
    # y = k(1+i)(c-i). The added exterior component is r (0,y,1)(0,y,1)*.
    u, v = k*(c+1), k*(c-1)
    r = F(c*(c-1), 4*(c+1)+(2*k*k+4*k)*(c*c+1))
    return (1, c*c+r*(u*u+v*v), r, c, 0, 0, 0, r*u, r*v)


def new_column(a, b):
    # epsilon = a+ib in {1,i}
    return (1, F(9,4), F(1,2), F(-1,2), 1, F(a,2), F(-b,2),
            F(-a,4)-b, a-F(b,4))


ORIGIN = pure(0, 0)
ROWS = [ORIGIN, pure(1, 0), new_row(2, 0), new_row(3, 1), new_row(4, 1)]
COLS = [ORIGIN, pure(0, 1), pure(0, 2), new_column(1, 0), new_column(0, 1)]


def cell(row, col):
    return minus(add(row, col), ORIGIN)


def psd_rank(m):
    # Eliminate first coordinate. Test both diagonal entries and determinant.
    a, b, c, x, y, u, v, s, t = m
    assert a == 1
    p, q = b-x*x-y*y, c-u*u-v*v
    re, im = s-x*u-y*v, t+x*v-y*u
    det = p*q-re*re-im*im
    assert min(p, q, det) >= 0, m
    return 1 + int(p+q > 0) + int(det > 0)


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in basis:
                basis[i] = [x/v[i] for x in v]
                break
            v = [x-v[i]*y for x, y in zip(v, basis[i])]
    return len(basis)


def extra(m, n):
    assert min(m, n) > 0
    return m*n-max(m, n, min(6, m*n))


def check():
    table = [[cell(r, c) for c in COLS] for r in ROWS]
    ranks = [[psd_rank(m) for m in row] for row in table]
    assert ranks == [[1 if i < 2 and j < 3 else 2 for j in range(5)] for i in range(5)]
    for i, j, k, h in product(range(5), repeat=4):
        assert add(table[i][j], table[k][h]) == add(table[i][h], table[k][j])
    for m in range(2, 6):
        for n in range(m, 6):
            box = [table[i][j] for i in range(m) for j in range(n)]
            assert rank(box) == m+n-1
            assert sum(psd_rank(a)-1 for a in box) == extra(m, n)
    # Independent orientations of the relation space. All entries of all cells.
    return dict(rank5=rank(sum(table, [])), ranks=ranks,
                rows=[list(map(str, r)) for r in ROWS], cols=[list(map(str, c)) for c in COLS],
                extra=[[extra(i, j) for j in range(1, 11)] for i in range(1, 11)])


if __name__ == '__main__':
    print(json.dumps(check(), sort_keys=True))
