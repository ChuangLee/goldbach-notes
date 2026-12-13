#!/usr/bin/env python3
# character side of the N-wall for prime modulus N: r(N) = (1/phi) sum_chi chi(-1) psi(N,chi)^2 on reduced classes.
# reads: mean |psi|^2 / (N log N), even/odd split, phase alignment needed vs observed. usage: chi.py N(prime)
import sys, json, math, cmath
import numpy as np
N = int(sys.argv[1]); phi = N - 1
isp = np.ones(N + 1, dtype=bool); isp[:2] = False
for p in range(2, math.isqrt(N) + 1):
    if isp[p]: isp[p * p::p] = False
assert isp[N]
def proot(n):
    fs = [q for q in range(2, n) if (n - 1) % q == 0 and isp[q]]
    for g in range(2, n):
        if all(pow(g, (n - 1) // q, n) != 1 for q in fs): return g
g = proot(N); ind = np.zeros(N, dtype=np.int64); x = 1
for k in range(phi): ind[x] = k; x = x * g % N
f = np.zeros(phi); pr = np.flatnonzero(isp[:N]); f[ind[pr]] = np.log(pr)          # Lambda on primes < N, indexed by discrete log
psi = np.fft.fft(f)                                                               # psi(N,chi_j), chi_j(g) = e(-j/phi)
sgn = np.where(np.arange(phi) % 2 == 0, 1.0, -1.0)                                # chi_j(-1) = (-1)^j
r = float((sgn * psi * psi).real.sum() / phi); direct = float(sum(math.log(p) * math.log(N - p) for p in pr if isp[N - p]))
nz = np.arange(1, phi); a2 = np.abs(psi[nz]) ** 2; z = (sgn[nz] * psi[nz] ** 2)
print(json.dumps(dict(N=N, r_weighted=round(r, 1), direct=round(direct, 1), main=round(float(psi[0].real ** 2 / phi), 1),
    mean_abs2_over_NlogN=round(float(a2.mean() / (N * math.log(N))), 4), even_minus_odd_over_total=round(float((sgn[nz] * a2).sum() / a2.sum()), 5),
    alignment=round(float(z.real.sum() / a2.sum()), 5), alignment_at_r0=round(float(-psi[0].real ** 2 / a2.sum()), 5), max_abs2_over_NlogN=round(float(a2.max() / (N * math.log(N))), 2))))
