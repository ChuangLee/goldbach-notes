"""X127. Unit-class centering, real observations and two explicitly marked controls.
Run at repository root with Python >=3.10 and numpy. The JSON defines normalizations.
"""
import json
from math import ceil, isqrt
from pathlib import Path
import numpy as np


def prime_table(n):
    ok = np.ones(n, dtype=bool)
    ok[:2] = False
    for p in range(2, isqrt(n-1)+1):
        if ok[p]:
            ok[p*p::p] = False
    primes = np.flatnonzero(ok)
    P = np.zeros(n)
    P[primes] = np.log(primes)
    return P, primes


def centers(n, primes, end):
    s = np.ones(end+1)
    phi = np.arange(end+1)
    for p in primes[primes <= end]:
        phi[p::p] -= phi[p::p] // p
        s[p::p] *= 1 + (1/(p-1) if n % p == 0 else -1/(p-1)**2)
    return s, phi


def correction(n, qs, s):
    # For each q, subtract both sides of the reflected diagonal.
    j = (n-1)//qs
    b = np.arange(len(s))
    a = np.r_[0, s[1:].cumsum()]
    return n/qs*s[qs] - 2*(a[j]-qs/n*(b*s).cumsum()[j])


def exact_residues(v, q, phi):
    bins = np.bincount(np.flatnonzero(v) % q, weights=v[v != 0], minlength=q)
    return bins - (len(v)/phi[q]) * (np.gcd(np.arange(q), q) == 1)


def fold(n, primes, v, qs, phi, s):
    # The convolution is used only for fast replication of many q's. Compare
    # against independently binned residue totals below.
    nc = 1 << (2*n-1).bit_length()
    z = np.fft.rfft(v, nc)
    sums = np.fft.irfft(z*z, nc)
    diffs = np.fft.irfft(z*z.conj(), nc)
    pos = np.arange(len(qs))
    cm = np.full(len(qs), sums[n])
    um = np.full(len(qs), diffs[0])
    for k in range(1, (n-1)//qs[0]+1):
        j = pos[k*qs < n]
        d = k*qs[j]
        cm[j] += sums[n-d] + sums[n+d]
        um[j] += 2*diffs[d]
    # The mixed term sum_{(N-p,q)=1} v(p) by inclusion-exclusion.
    end = int(qs[-1])
    mu = np.ones(end+1, dtype=int)
    exc = np.zeros(end+1)
    for p in primes[primes <= end]:
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        exc[p::p] += v[p]
    mixed = np.zeros(end+1)
    for d in np.flatnonzero(mu[1:])+1:
        mixed[d::d] += mu[d]*v[n-d::-d].sum()
    a = n/phi[qs]
    c = cm - 2*a*mixed[qs] + n*n/qs*s[qs]
    u = um - 2*a*(v.sum()-exc[qs]) + n*a
    for i in (0, len(qs)//4, len(qs)//2, -1):
        q = qs[i]
        f = exact_residues(v, q, phi)
        assert max(abs(c[i]-(f*f[(n-np.arange(q))%q]).sum()),
                   abs(u[i]-(f*f).sum())) < n*1e-8
    g = (v[1:]*v[:0:-1]).sum()
    assert abs(sums[n]-g) < n*1e-8
    return dict(G=g/n, C=c/n, U=u/n)


def signed(P, seed):
    # Leave the center out of both controls, and keep it in the observation P.
    n = len(P)
    left = np.flatnonzero((P[1:n//2] * P[n-1:n//2:-1]) > 0)+1
    xi = np.random.default_rng(seed).choice([-1, 1], len(left))
    vs = [P.copy(), P.copy()]
    for v, sign in zip(vs, (1, -1)):
        v[n//2] = 0
        v[left] *= 1+xi
        v[n-left] *= 1+sign*xi
    return vs


def spectrum(v, q, phi):
    z = np.fft.rfft(exact_residues(v, q, phi))
    return (np.fft.irfft(z*z, q)/len(v),
            np.fft.irfft(z*z.conj(), q)/len(v))


def experiment(n, seed):
    p, primes = prime_table(n)
    # An isolated reference: odd positive differences exactly reproduce P/log.
    z = np.fft.rfft((p > 0).astype(float), 1 << (2*n-1).bit_length())
    assert np.allclose(np.fft.irfft(z*z.conj())[1:n-2:2], (p[3::2] > 0), atol=1e-7)
    odd = primes[1:]
    div = odd[n%odd == 0]
    singular = 1.320323631693739 * np.prod((div-1)/(div-2))
    q0 = ceil(n**.625)
    h = ceil(n**1.125/q0)
    qs = np.arange(q0+1, 2*q0+1)
    s, phi = centers(n, primes, 2*q0)
    d = correction(n, qs, s)
    s0 = np.r_[0., np.arange(1,len(s))/phi[1:]]
    d0 = correction(n, qs, s0)
    plus, minus = signed(p, seed)
    rows = [fold(n, primes, v, qs, phi, s) for v in (p, plus, minus)]
    real, hot, cold = rows
    assert cold['G'] == 0
    gap = hot['G'] - cold['G']

    def scan(values):
        prefix = np.r_[0, np.cumsum(values)]
        w = (prefix[h:] - prefix[:-h])/h
        i = int(np.argmax(np.abs(w)))
        return dict(mean=values.mean(), peak=w[i], start=q0+i)

    true = dict(G=real['G'], S=singular, D=d.mean(), C=real['C'].mean(),
                U=real['U'].mean(), C_plus_D_minus_G=scan(real['C']+d-real['G']),
                C_plus_S_minus_G=scan(real['C']+singular-real['G']),
                U_plus_D0_minus_energy=scan(real['U']+d0-(p*p).sum()/n))
    effect = hot['C']-cold['C']
    test = dict(seed=seed, Gplus=hot['G'], Gminus=cold['G'],
                Cplus=hot['C'].mean(), Cminus=cold['C'].mean(),
                Uplus=hot['U'].mean(), Uminus=cold['U'].mean(),
                delta_C_minus_delta_G=scan(effect-gap), delta_U=scan(hot['U']-cold['U']),
                all_q_correct=int((effect > 0).sum()), all_q_min_delta=effect.min(),
                all_q_max_delta=effect.max(), max_abs_delta_U=abs(hot['U']-cold['U']).max())
    # Entire shifts on a predetermined subgrid, including both odd and even moduli.
    peak_other = [0., 0.]
    peak_aligned_error = 0.
    ix = np.linspace(0,len(qs)-1,16,dtype=int)
    for i in ix:
        q = qs[i]
        (a,b), (x,y) = [spectrum(v,q,phi) for v in (plus,minus)]
        assert abs((a-x)[n%q]-effect[i]) < 1e-8
        peak_aligned_error = max(peak_aligned_error, abs((a-x)[n%q]-gap))
        peak_other[0] = max(peak_other[0], abs(np.delete(a-x,n%q)).max())
        peak_other[1] = max(peak_other[1], abs(b-y).max())
    test.update(grid=qs[ix].tolist(), max_other_sum=peak_other[0],
                max_any_difference=peak_other[1], max_grid_aligned_error=peak_aligned_error)
    return dict(N=n, Q=q0, H=h, windows=q0-h+1, observed=true, marked=test)


if __name__ == '__main__':
    ns = (2**16, 2**18, 2**18+2, 10**6, 1021020, 2**20, 2**21+6, 2**22)
    data = dict(normalization='G,C,U and energy divided by N. D, S as in ROW.md. '
                 'peak is signed at maximum absolute block average, left endpoint excluded. '
                 'Other shifts tested on grid only. Controls synthetic, true 2 retained.',
                results=[experiment(n, 127+i) for i,n in enumerate(ns)])
    print(json.dumps(data, indent=1, default=lambda t: t.item()))
