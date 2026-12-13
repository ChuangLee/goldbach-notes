"""Optional synthesis from scratch with NumPy and SciPy. The saved results
are consumed by machine.py without running either optimizer."""
from fractions import Fraction
from math import isqrt, lcm
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import lu_factor
from scipy.optimize import linprog, minimize
from scipy.sparse import coo_matrix, diags, vstack
from scipy.sparse.linalg import splu

from machine import PERIOD, SMALL, dictionary, moduli, sample, write


def incidence(rows):
    src, dst = zip(*((i, j) for j, row in enumerate(rows) for i in row))
    return coo_matrix((np.ones(len(src)), (src, dst))).tocsr()


def views(ms, rank):
    labels = {}
    keys = moduli(rank)
    mat = incidence([[labels.setdefault((d, m % d), len(labels)) for d in keys]
                     for m in ms])
    return mat, labels


def lift(mat, x):
    # Use a pivoted subset to refine the nonintegral coordinates in base 10^7.
    # Each pass keeps the entire residual in integers.
    z = np.rint(x).astype('int64')
    ids = np.flatnonzero(abs(x-z) > 1e-7)
    A = mat[:, ids].tocsr()
    _, piv = lu_factor(A.toarray())
    rows = np.arange(A.shape[0])
    for i, k in enumerate(piv):
        rows[i], rows[k] = rows[k], rows[i]
    rows = rows[:len(ids)]
    solve = splu(A[rows].tocsc()).solve
    a = A.astype('int64')
    residual = -(mat @ z).astype('int64')
    base, total = 10**7, 1
    acc = np.zeros(len(ids), dtype=object)
    for _ in range(56):
        digit = np.rint(solve(residual[rows].astype(float))*base).astype('int64')
        residual = base*residual - a @ digit
        assert max(abs(residual)) < 10000
        total *= base
        acc = acc*base + digit.astype(object)
    den = lcm(*(Fraction(int(t), total).limit_denominator(isqrt(total)//1000).denominator
                for t in acc))
    change = z.astype(object)*den
    change[ids] += (den*acc+total//2)//total
    ij = mat.tocoo()
    test = np.zeros(mat.shape[0], dtype=object)
    np.add.at(test, ij.row, change[ij.col])
    assert not any(test) and max(abs(change)) <= den
    return den, list(map(int, change))


def filter_weights(history, labels, joint, word, shifts):
    # Approximate the joint cost through the old constraints and fourth-order
    # residues. Use this fit only to generate an integer candidate.
    size = np.asarray(history.sum(axis=1)).ravel()
    scale = 1/np.sqrt(size)
    A = diags(scale) @ history
    AT = A.T.tocsr()
    x = np.zeros(len(scale))
    for eps, steps in ((.05, 200), (.005, 350), (.0003, 650)):
        def loss(z):
            e = joint-AT @ z
            p = np.hypot(e, eps)
            return p.sum(), -(A @ (e/p))
        fit = minimize(loss, x, method='L-BFGS-B', jac=True,
                       options=dict(maxiter=steps, maxcor=8, ftol=1e-10))
        x = fit.x
    old, new = np.split(x*scale, [len(x)-len(labels)])
    # Replace all the labelled projections by translations of one binary word.
    want = np.zeros(PERIOD)
    for (d, rem), j in labels.items():
        want[rem::d] += new[j]
    rank = sum((np.arange(PERIOD) % p == 0).astype(int) for p in SMALL)
    wave = np.fft.fft(np.array(word)[rank])
    spec = np.fft.fft(want)
    use = abs(wave) > 1e-6
    spec[use] /= wave[use]
    spec[~use] = 0
    taps = np.fft.ifft(spec).real[-np.asarray(shifts) % PERIOD]
    unit = 10**8
    return [unit, *[np.rint(unit*v).astype('int64').tolist() for v in (old, taps)]]


def run(out):
    ms, rows, joint, target, delta = sample()
    gate, shifts = max(dictionary(ms, delta), key=lambda item: item[0]['energy'])
    base = incidence(rows)
    triples, _ = views(ms, 3)
    mat = vstack([base, triples], format='csc')
    result = linprog(target, A_eq=mat, b_eq=np.zeros(mat.shape[0]), bounds=(-1, 1),
                     method='highs-ipm')
    assert result.success and result.fun+sum(target) < 0
    write(out/'silent.z', lift(mat, result.x))
    fourth, labels = views(ms, 4)
    data = filter_weights(vstack([base, fourth], format='csr'), labels,
                          np.array(joint), gate['word'], shifts)
    write(out/'filter.z', data)


if __name__ == '__main__':
    run(Path(sys.argv[1]))
