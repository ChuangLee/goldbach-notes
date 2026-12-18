"""Replay the sharp modulus intervals in RESULTS.md with prime weights only."""
import json
from math import ceil, gcd, isqrt, log
from pathlib import Path
import numpy as np


def primes_and_model(n, k):
    sieve = np.ones(n, dtype=np.bool_)
    sieve[:2] = False
    for p in range(2, 1 + isqrt(n - 1)):
        if sieve[p]:
            sieve[p*p::p] = False
    primes = np.flatnonzero(sieve)
    prime = np.zeros(n)
    prime[primes] = np.log(primes)
    # 2 times the twin prime constant, used only for the infinite-series comparison.
    odd = primes[1:]
    d = odd[(n % odd) == 0]
    singular = 1.320323631693739 * np.prod((d - 1) / (d - 2))

    mu, phi = np.ones(k + 1, dtype=int), np.arange(k + 1)
    for p in primes[primes <= k]:
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        phi[p::p] -= phi[p::p] // p
    model = np.zeros(n)
    for d in range(1, k + 1):
        u = d * sum(mu[r] * mu[r//d] / phi[r] for r in range(d, k+1, d))
        model[d::d] += u
    # c_r(n) = mu(r/g) phi(r) / phi(r/g) for g = gcd(n,r).
    partial = sum(mu[r]**2 * mu[r//gcd(r,n)] / (phi[r] * phi[r//gcd(r,n)])
                  for r in range(1, k+1))
    return prime, model, singular, partial


def scan(n, control=False, modulus=None, repair=False, single=False):
    eta = 1 / 8
    k0 = int(n ** (0.5 - eta)) if modulus is None else modulus - 1
    q0 = ceil(n**0.75) if single else ceil(n / k0)
    k = 1 if control else k0
    if repair:
        k = modulus * k0
    p, model, singular, partial = primes_and_model(n, k)
    f = p - model
    g = (p[1:] * p[:0:-1]).sum() / n
    diagonal = (f[1:] * f[:0:-1]).sum() / n
    energy = (f * f).sum() / n
    size = 1 << (2*n-1).bit_length()
    spec = np.fft.rfft(f, size)
    sums = np.fft.irfft(spec**2, size) / n
    diffs = np.fft.irfft(abs(spec)**2, size) / n
    # q-indexed array for q0 < q <= 2q0. Separate exact diagonal and all aliases.
    idx = np.arange(q0+1, 2*q0+1)
    c = np.full(q0, diagonal)
    u = np.full(q0, energy)
    for step in range(1, (n-2)//(q0+1) + 1):
        offsets = step * idx
        offsets = offsets[offsets <= n-2]
        c[:len(offsets)] += sums[n-offsets] + sums[n+offsets]
        u[:len(offsets)] += 2 * diffs[offsets]
    # Independent residue aggregation at the ends and interior.
    check = []
    for j in (0, q0//4, q0//2, q0-1):
        q = int(idx[j])
        bins = np.bincount(np.arange(n) % q, weights=f, minlength=q)
        cov = (bins * bins[(n-np.arange(q)) % q]).sum() / n
        var = (bins*bins).sum() / n
        check.append(max(abs(cov-c[j]), abs(var-u[j])))
    assert max(check) < 1e-8
    if single:
        mask = p[idx] > 0
        assert q0**2 > n
        # A nonzero offset below N can be divisible by at most one of these primes.
        off = np.r_[sums[2:n], sums[n+1:2*n-1]]
        ms = np.mean((c[mask]-diagonal)**2)
        cap = (2*((n-2)//(q0+1))) * np.sum(off*off)/mask.sum()
        assert ms <= cap
        return dict(N=n, K=k, Q=q0, prime_moduli=int(mask.sum()),
                    rms_C_minus_D=ms**0.5, rms_cap=cap**0.5,
                    max_abs_C_minus_D=abs(c[mask]-diagonal).max(),
                    rms_U_minus_U_diag=np.mean((u[mask]-energy)**2)**0.5)
    if modulus is not None:
        same = (idx % modulus == 0)
        picked = int(np.flatnonzero(same)[len(idx[same]) // 2])
        q = int(idx[picked])
        bins = np.bincount(np.arange(n) % q, weights=f, minlength=q)
        assert abs((bins*bins[(n-np.arange(q)) % q]).sum()/n - c[picked]) < 1e-8
        return dict(N=n, K=k, Q=q0, modulus=modulus, samples=int(same.sum()),
                    all_C_minus_D=c.mean()-diagonal, restricted_C_minus_D=c[same].mean()-diagonal,
                    other_C_minus_D=c[~same].mean()-diagonal, direct_error_lt=1e-8)
    h = ceil(n ** (1+eta) / q0)
    prefix = np.r_[0, np.cumsum(c - diagonal)]
    short = (prefix[h:] - prefix[:-h]) / h
    peak = int(np.argmax(abs(short)))
    return dict(N=n, K=k, Q=q0, H=h, G=g, S=singular, S_K=partial, D=diagonal,
                D_minus_target=diagonal-(g-singular), D_minus_truncated=diagonal-(g-partial),
                C=c.mean(), C_minus_D=c.mean()-diagonal, U=u.mean(), U_diag=energy,
                log_N_over_K=log(n/k), windows=len(short), worst_Q=q0+peak,
                worst_C_minus_D=short[peak], direct_error_lt=1e-8)


if __name__ == "__main__":
    payload = dict(normalization="G,D,C,U and all errors divided by N",
                   true=[scan(n) for n in (2**16, 2**18, 2**18+2, 10**6, 1021020, 2**20)],
                   single=scan(2**20, single=True),
                   outside=[scan(2**20, control=True)],
                   dyadic=[scan(p*(2**p), modulus=p) for p in (11, 13, 17)],
                   restored=[scan(p*(2**p), modulus=p, repair=True) for p in (11, 13, 17)],
                   multiples=[scan(2*p**power, modulus=p)
                              for p, power in ((5, 8), (7, 7), (13, 5), (29, 4), (83, 3), (97, 3))])
    report = json.dumps(payload, ensure_ascii=False, indent=2, default=float)
    Path(__file__).with_name("sharp.json").write_text(report + "\n")
    print(report)
