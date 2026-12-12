"""Finite two-sided zero sums and Euler/trivial-zero corrections, for N=2p."""
import math

import numpy as np
from scipy.special import roots_legendre

from energy import ROOT, Units, bump, data_for, mangoldt, primitive, save


def zero_sums(zs, n, order):
    nodes, weights = roots_legendre(order)
    u = 0.5+nodes/6
    quad = weights*bump(nodes)/6
    # N^(i gamma) W(gamma) = integral w(u)/sqrt(u) exp(i gamma log(Nu)) du.
    return -(np.exp(1j*np.outer(zs, np.log(n*u))) @ (quad/np.sqrt(u)))


def main():
    p = 10009
    n = 2*p
    zeros = np.genfromtxt(ROOT/'zeros.csv', delimiter=',', names=True)
    g = primitive(p, p-1)
    assert np.all(zeros['g'] == g) and set(zeros['k']) == {1, 2, 17}
    lam = mangoldt(2*n//3)
    group, r, idx, _ = data_for(n, lam)
    A = group.transform(idx, lam[r]*bump((6*r-3*n)/n)/math.sqrt(n))
    pg = Units(p)
    u2 = np.array([2**j for j in range(1, n.bit_length()) if n <= 3*2**j <= 2*n])
    log2powers = pg.locations(u2)
    nodes, weights = roots_legendre(256)
    u = 0.5+nodes/6
    rows = []
    for k in (1, 2, 17):
        zs = zeros['gamma'][zeros['k']==k]
        assert zs.min() < -359 and zs.max() > 359
        terms = zero_sums(zs, n, 256)
        reference = zero_sums(zs, n, 384)
        # L(s,chi*) counts powers of 2; A for modulus 2p excludes them.
        missing = np.dot(bump((6*u2-3*n)/n),
                         np.exp(2j*np.pi*k*log2powers/(p-1)))*math.log(2)/math.sqrt(n)
        # Sum the trivial zeros -a-2j geometrically (a=k mod 2).
        trivial = -np.dot(weights*bump(nodes)/6, (n*u)**(-(k%2))/(u*(1-(n*u)**-2)))/math.sqrt(n)
        for t in (40, 80, 120, 180, 360):
            use = abs(zs) <= t
            s = terms[use].sum()
            pred = s + trivial - missing
            rows.append(dict(k=k, T=t, zeros=use.sum(), A_real=A[k].real, A_imag=A[k].imag,
                             sum_real=s.real, sum_imag=s.imag, euler_real=missing.real,
                             euler_imag=missing.imag, trivial=trivial, raw_error=abs(s-A[k]),
                             raw_relative=abs(s-A[k])/abs(A[k]), corrected_error=abs(pred-A[k]),
                             corrected_relative=abs(pred-A[k])/abs(A[k]),
                             quadrature_diff=abs(s-reference[use].sum())))
    save('zero_check', rows)


if __name__ == '__main__':
    main()
