"""Full character transforms, diagnostics and machine-readable tables for E3."""
import csv
import math
from pathlib import Path

import numpy as np
from scipy import fft, integrate

ROOT = Path(__file__).resolve().parent
C2 = 0.66016181584686957393
CYCLIC = [2*p for p in (5003, 10009, 50021, 150001, 500501, 1500283, 5003951)]
MANY = [210*p for p in (47, 251, 1301, 5003, 15013, 47501)]
EXTRA = [2**14, 2**24, 2**10*3*211, 2**11*3*1579]
MODULI = CYCLIC + MANY + EXTRA
LAGS = [1, 2, 3, 4, 8, 16, 32, 64]
GRID = [0.000001, 0.00001, 0.0001, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]


def factors(n):
    fac = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            fac[p] = fac.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        fac[n] = 1
    return fac


def phi(n):
    return math.prod((p-1)*p**(e-1) for p, e in factors(n).items())


def divisors(n):
    ds = [1]
    for p, e in factors(n).items():
        ds = [d*p**j for d in ds for j in range(e+1)]
    return sorted(ds)


def primitive(q, order):
    ps = factors(order)
    return next(g for g in range(2, q) if math.gcd(g, q) == 1
                and all(pow(g, order//p, q) != 1 for p in ps))


def log_table(q, g, order, signed=False):
    table = np.full(q, -1, np.int32)
    a = 1
    for j in range(order):
        table[a] = j
        if signed:
            table[q-a] = order+j
        a = a*g % q
    assert a == 1 and np.count_nonzero(table >= 0) == phi(q)
    return table


def conductors(idx, p, e):
    # For nonzero idx the conductor exponent is e - v_p(idx).
    out = np.full(len(idx), p**e, dtype=np.int32)
    for j in range(1, e):
        out[idx % p**j == 0] //= p
    out[idx == 0] = 1
    return out


class Units:
    def __init__(self, n):
        self.shape = []
        self.tables = []
        self.odd = np.array([False])
        self.cond = np.array([1], dtype=np.int32)
        for p, e in factors(n).items():
            q = p**e
            if q == 2:
                continue  # inputs have already passed the coprimality test
            order = phi(q)
            k = np.arange(order, dtype=np.int32)
            if p == 2 and e >= 3:
                half = order//2
                self.shape.extend([2, half])
                table = log_table(q, 5, half, signed=True)
                sign = k >= half
                c = conductors(k % half, 2, e)
                c[half] = 4
            else:
                self.shape.append(order)
                table = log_table(q, primitive(q, order), order)
                sign = k % 2 == 1
                c = conductors(k, p, e)
            self.tables.append((q, order, table))
            self.odd = (self.odd[:, None] ^ sign).ravel()
            self.cond = (self.cond[:, None] * c).ravel()
        assert len(self.cond) == phi(n)
        ds, counts = np.unique(self.cond, return_counts=True)
        for d in divisors(n):
            assert counts[d % ds == 0].sum() == phi(d)
        assert self.odd.sum() == phi(n)//2

    def locations(self, residues):
        idx = np.zeros(len(residues), dtype=np.int32)
        for q, order, table in self.tables:
            local = table[residues % q]
            assert local.min() >= 0
            idx = idx*order+local
        return idx

    def transform(self, idx, weights):
        buf = np.zeros(len(self.cond), dtype=weights.dtype)
        buf[idx] = weights
        # The unnormalized positive-sign DFT gives chi_g(g)=exp(+2 pi i/h).
        return fft.ifftn(buf.reshape(self.shape), norm="forward").ravel()


def selftest():
    for n in (8, 12, 16, 18, 30, 50, 72, 210, 360):
        group = Units(n)
        r = np.array([i for i in range(1, n) if math.gcd(i, n) == 1])
        idx = group.locations(r)
        assert len(np.unique(idx)) == len(r)
        coord = np.array(np.unravel_index(idx, group.shape)).T
        ks = np.array(list(np.ndindex(tuple(group.shape))))
        chars = np.exp(2j*np.pi*((ks/np.array(group.shape)) @ coord.T))
        a = np.sin(r) + 1j*np.cos(2*r)
        assert np.max(abs(chars @ a-group.transform(idx, a))) < 1e-10
        assert np.array_equal(chars[:, -1].real < 0, group.odd)
        for d in divisors(n):
            kernel = (r-1) % d == 0
            assert np.array_equal(np.all(abs(chars[:, kernel]-1) < 1e-10, axis=1),
                                  d % group.cond == 0)


def mangoldt(limit):
    sieve = np.ones(limit+1, dtype=bool)
    sieve[:2] = False
    for p in range(2, math.isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = False
    primes = np.flatnonzero(sieve)
    lam = np.zeros(limit+1)
    lam[primes] = np.log(primes)
    for p in primes[primes <= math.isqrt(limit)]:
        v = int(p)**2
        while v <= limit:
            lam[v] = math.log(p)
            v *= int(p)
    return lam


def bump(t):
    t = np.asarray(t, dtype=float)
    b = np.zeros_like(t)
    inside = abs(t) < 1
    b[inside] = np.exp(-1/(1-t[inside]**2))
    return b


CW = dict(sharp=1/3, bump=integrate.quad(lambda t: float(bump(t))**2, 0, 1,
                                         epsabs=1e-15, epsrel=1e-13)[0]/3)


def distribution(x, logphi):
    s = np.sort(x)
    n = len(s)
    cdf = -np.expm1(-s)
    delta = np.arange(1, n+1)/n - cdf
    q10, q50, q90, q99 = np.quantile(s, [.1, .5, .9, .99])
    return dict(count=n, mean=s.mean(), var=s.var(), q10=q10, q50=q50, q90=q90,
                q99=q99, maximum=s[-1], KS=max(delta.max(), 1/n-delta.min()),
                max_over_logphi=s[-1]/logphi)


def pair_stats(delta):
    order = np.argsort(-abs(delta), kind='stable')
    v = delta[order]
    net = np.cumsum(v)
    gross = np.cumsum(abs(v))
    assert net[-1] > 0
    q10, q50, q90 = np.quantile(delta, [.1, .5, .9])
    stats = dict(count=len(delta), mean=delta.mean(), sd=delta.std(), positive=(delta>0).mean(),
                 q10=q10, q50=q50, q90=q90, first_pair_share=delta[0]/net[-1])
    for t in (50, 90):
        stats[f'net{t}'] = (1+np.flatnonzero(net >= net[-1]*t/100)[0])/len(v)
        stats[f'abs{t}'] = (1+np.searchsorted(gross, gross[-1]*t/100))/len(v)
    curve = []
    for m in sorted({1} | {math.ceil(f*len(v)) for f in GRID}):
        curve.append(dict(pairs=m, fraction=m/len(v), net_share=net[m-1]/net[-1],
                          abs_share=gross[m-1]/gross[-1]))
    return stats, curve


def data_for(n, lam):
    group = Units(n)
    lo, hi = (n+2)//3, 2*n//3
    r = np.flatnonzero(lam[lo:hi+1])+lo
    r = r[np.gcd(r,n) == 1]
    idx = group.locations(r)
    window = lam[n-r].copy()
    for p in factors(n):
        assert np.all((n-r) % p != 0)
    return group, r, idx, window


def measure(n, lam, out):
    group, r, idx, partner = data_for(n, lam)
    h = len(group.cond)
    series = 2*C2*math.prod((p-1)/(p-2) for p in factors(n) if p>2)
    dvals = np.unique(group.cond)
    for weight in CW:
        key = dict(N=n, weight=weight)
        w = np.ones(len(r)) if weight == 'sharp' else bump((6*r-3*n)/n)
        a = lam[r]*w/math.sqrt(n)
        D = np.dot(a,a)
        G = np.dot(a,partner*w/math.sqrt(n))
        A = group.transform(idx, a)
        x = (A.real**2 + A.imag**2)/D
        even = x[~group.odd]
        odd = x[group.odd]
        ee, eo = even.sum()*D, odd.sum()*D
        err_e = abs(ee/(h/2*(D+G))-1)
        err_o = abs(eo/(h/2*(D-G))-1)
        assert max(err_e, err_o) < 1e-10
        out['summary'].append(dict(**key, phi=h, D=D, G=G, G_over_D=G/D,
                                   singular=series, HL_ratio=G/(CW[weight]*series),
                                   odd_over_even=eo/ee, err_even=err_e, err_odd=err_o,
                                   principal_share=abs(A[0])**2/(h*G)))
        for name, xs in [('even',even), ('odd',odd)]:
            out['distribution'].append(dict(**key, parity=name,
                max_excl_principal_over_logphi=(xs[1:] if name=='even' else xs).max()/math.log(h),
                **distribution(xs, math.log(h))))
        del even, odd
        net_sum = 0
        for d in dvals:
            mask = group.cond == d
            odd_d = group.odd[mask]
            xd = x[mask]
            ed = xd[~odd_d].sum()*D
            od = xd[odd_d].sum()*D
            net_sum += ed-od
            out['conductors'].append(dict(**key, d=d, even_count=len(xd)-odd_d.sum(),
                odd_count=odd_d.sum(), even_energy=ed, odd_energy=od, net=ed-od,
                net_share=(ed-od)/(h*G)))
        assert abs(net_sum/(h*G)-1) < 1e-10
        # Orthogonality in U(d) gives an independent conductor-sum check.
        # All input residues are units modulo every d dividing n.
        groups = out['conductors'][-len(dvals):]
        residuals = []
        for d in divisors(n):
            mass = np.bincount(r % d, weights=a, minlength=d)
            direct = phi(d)*(mass[0]**2 + np.dot(mass[1:],mass[:0:-1]))
            grouped = math.fsum(row['net'] for row in groups if d % row['d'] == 0)
            residuals.append(abs(grouped-direct)/(h*G))
        out['summary'][-1]['conductor_check'] = max(residuals)
        assert max(residuals) < 1e-10
        if n in CYCLIC:
            for lag in LAGS:
                # Periodic correlation; sum A is zero since a(1)=0.
                z = (np.vdot(A[:-lag], A[lag:])+np.vdot(A[-lag:], A[:lag]))/(h*D)
                # Independent check from the Fourier transform of the squared weights.
                pred = np.dot(a*a, np.exp(2j*np.pi*lag*idx.astype(float)/h))/D
                assert abs(z-pred) < 1e-12
                out['correlation'].append(dict(**key, lag=lag, real=z.real, imag=z.imag,
                                               magnitude=abs(z)))
            delta = x[::2]-x[1::2]
            rng = np.random.default_rng(np.random.SeedSequence([20261208,n,int(weight=='bump')]))
            noise = rng.exponential(1+G/D,h//2)-rng.exponential(1-G/D,h//2)
            # Remove the pair containing the principal character and fit only
            # the two remaining means for this additional shape comparison.
            bulk_e, bulk_o = x[2::2].mean(), x[3::2].mean()
            bulk_noise = rng.exponential(bulk_e,h//2-1)-rng.exponential(bulk_o,h//2-1)
            for name, ds in [('data',delta), ('null',noise), ('bulk',delta[1:]),
                             ('bulk_null',bulk_noise)]:
                stats, curve = pair_stats(ds)
                out['pairs'].append(dict(**key, sample=name, **stats))
                out['lorenz'].extend(dict(**key, sample=name, **s) for s in curve)
        print(n, weight, f'G/D={G/D:.5f} err={max(err_o,err_e):.2e}', flush=True)


def save(name, rows):
    with (ROOT/f'{name}.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    selftest()
    lam = mangoldt(2*max(MODULI)//3)
    out = {k: [] for k in ('summary','distribution','conductors','pairs','lorenz','correlation')}
    for n in MODULI:
        measure(n, lam, out)
    for name, rows in out.items():
        save(name, rows)
