"""Independent decomposition of (1) in ONE.md. Uses all shifts, not just primes."""
from mirror import centers, fold, prime_table
import json
from math import ceil, gcd, log
import numpy as np


def statistics(a):
    return dict(count=len(a), mean=a.mean(), rms=np.sqrt((a*a).mean()),
                peak=a[np.argmax(np.abs(a))])


def run(n):
    q0 = ceil(n**.75)
    qs = np.arange(q0+1, 2*q0+1)
    p, primes = prime_table(n)
    _, allprimes = prime_table(2*n)
    # S(s) for even s, retaining all prime factors even when s exceeds n.
    S = np.zeros(2*n)
    S[::2] = 1.320323631693739
    for r in allprimes[1:]:
        S[2*r::2*r] *= (r-1)/(r-2)
    s, phi = centers(n, primes, 2*q0)
    real = fold(n, primes, p, qs, phi, s)
    diff = real['C']-real['G']+S[n]
    model = S[n]-n/qs*s[qs]
    size = 1 << (2*n-1).bit_length()
    rr = np.fft.irfft(np.fft.rfft(p, size)**2, size)
    alias = np.zeros(len(qs))
    for j in range(1, (n-1)//qs[0]+1):
        mask = j*qs < n
        off = j*qs[mask]
        pair = (1-off/n)*(S[n-off]+S[n+off])
        model[mask] += pair
        alias[mask] += (rr[n-off]+rr[n+off])/n-pair
    # Rebuild the remaining term without a convolution.
    cross = np.zeros(len(qs))
    for i,q in enumerate(qs):
        if i not in (0, 1, len(qs)//2, len(qs)-1):
            continue
        cross[i] = 2*(n*s[q]/q - p[primes[np.gcd(n-primes, q) == 1]].sum()/phi[q])
        assert abs(diff[i]-alias[i]-model[i]-cross[i]) < 1e-8
    fields = dict(error=diff, local=model, displaced=alias, mixed=diff-alias-model)
    return dict(n=n, q0=q0, **{name: {key: statistics(a[ix]) for key,a in fields.items()}
                                    for name,ix in (('all',slice(None)),('prime',p[qs]>0))})


def finite_vs_full():
    # Independent calculation of the term in (4) by the finite triangle.
    # For primorial n, A=sum h_n(d)/d factors as the indicated Euler product.
    _, ps = prime_table(200001)
    c = np.prod(1-1/(ps[1:]*(ps[1:]-1.)**2))
    n = 1
    rows = []
    for y in ps[:100]:
        y = int(y)
        n *= y
        if y not in (13,31,71,181,541):
            continue
        x = log(log(n))
        full = 1.320323631693739*np.prod([(t-1)/(t-2) for t in ps if 2<t<=y])
        a = 1.5*c
        for t in ps[1:]:
            if t>y:
                break
            a *= (1+1/(t*(t-1)))/(1-1/(t*(t-1)**2))
        eff = a*x-2*sum((1-j/x)*j/sum(gcd(b,j)==1 for b in range(j))
                        for j in range(1,ceil(x)))
        rows.append(dict(last=y, bits=n.bit_length(), x=x, effective=eff, full=full))
    return rows


if __name__ == '__main__':
    data = dict(normalization='C_q/N-G/N+S(N) = local + displaced + mixed',
                cases=[run(n) for n in (2**16,2**18,10**6,1021020,2**20)],
                primorial=finite_vs_full())
    print(json.dumps(data, indent=1, default=lambda v: v.item()))
