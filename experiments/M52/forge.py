"""Optional synthesis, uses NumPy and SciPy. Replay checks everything in integers."""
from fractions import Fraction
import json
from math import lcm
from pathlib import Path
import sys
import zlib

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csc_matrix, vstack

from carry import N, NEIGHBOURS, audit, sample


def matrix(rows):
    i, j, v = zip(*((i, j, value) for j, row in enumerate(rows)
                    for i, value in row.items() if value))
    return coo_matrix((v, (i, j)), shape=(max(i)+1, len(rows)), dtype=np.int64).tocsc()


def rational_vertex(a, x):
    # Pick a square subsystem on free variables. Check all discarded rows in audit.
    z = np.rint(x).astype(np.int64)
    ids = np.flatnonzero(abs(z-x) > 1e-7)
    z[ids] = 0
    free = a[:, ids].toarray()
    n = len(ids)
    _, _, piv = qr(free.T, pivoting=True, mode='economic')
    eq = np.column_stack((free, -(a @ z)))[piv[:n]].tolist()
    prev = 1
    for k in range(n):
        j = next(j for j in range(k, n) if eq[j][k])
        eq[j], eq[k] = eq[k], eq[j]
        p = eq[k][k]
        for row in eq[k+1:]:
            row[k+1:] = [(p*t-row[k]*u)//prev for t, u in zip(row[k+1:], eq[k][k+1:])]
        prev = p
    vals = [Fraction(0)]*n
    for i in reversed(range(n)):
        rhs = eq[i][-1] - sum(eq[i][j]*vals[j] for j in range(i+1, n))
        vals[i] = Fraction(rhs, eq[i][i])
    den = lcm(*(v.denominator for v in vals))
    num = [den*t for t in z.tolist()]
    for j, v in zip(ids, vals):
        num[j] = int(den*v)
    return den, num


def run(out, n):
    out.mkdir(exist_ok=False)
    base, last, triple, odd, cross, cost, size = sample(n)
    a = matrix(base)
    assert a.shape == (size, len(cost))

    def solve(mat):
        lp = linprog(cost, A_eq=mat, b_eq=np.zeros(mat.shape[0]),
                     bounds=(-1, 1), method='highs-ipm')
        if not lp.success:
            raise RuntimeError(lp.message)
        return lp

    stripped = vstack([a, csc_matrix([odd])], format='csc')
    if n in NEIGHBOURS:
        stripped = vstack([stripped, csc_matrix([cross]), matrix(last)], format='csc')
    lp = solve(stripped)
    print(n, 'odd', lp.fun+sum(cost), flush=True)
    den, num = rational_vertex(stripped, lp.x)
    data = json.dumps([den, num], separators=(',', ':')).encode()
    (out/'change.z').write_bytes(zlib.compress(data, 9))
    price = {'scale': 10**8}
    for name, extra in [('extend', matrix(last)), ('join', csc_matrix([triple])),
                        ('cross', csc_matrix([cross]))]:
        lp = solve(vstack([a, extra], format='csc'))
        print(n, name, lp.fun+sum(cost), flush=True)
        dual = lp.eqlin.marginals
        price[name] = [round(price['scale']*float(v)) for v in dual]
    (out/'prices.json').write_text(json.dumps(price, separators=(',', ':'))+'\n')
    print(json.dumps(audit(out, n), indent=2))


if __name__ == '__main__':
    root = Path(sys.argv[1])
    root.mkdir(exist_ok=False)
    for n in (N, *NEIGHBOURS):
        run(root/str(n), n)
