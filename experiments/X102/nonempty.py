"""Finite checks for NONEMPTY.md. Only the algebraic identities are tested."""
from array import array
from math import fsum, log, sqrt
import json
from pathlib import Path
import sys


def zeros(N):
    return array('d', [0.]) * (N+1)


def input_table(N):
    mu = array('b', [1])*(N+1)
    prime = bytearray([1])*(N+1)
    prime[0] = prime[1] = 0
    L = zeros(N)
    for p in range(2,N+1):
        if prime[p]:
            for j in range(2*p,N+1,p):
                prime[j] = 0
            for j in range(p,N+1,p):
                mu[j] = -mu[j]
            for j in range(p*p,N+1,p*p):
                mu[j] = 0
            v = p
            while v <= N:
                L[v] = log(p)
                v *= p
    return mu, prime, L


def smooth(x):
    # C^2 finite test only. The proof uses a fixed smooth step.
    if x <= 1: return 0.
    if x >= 2: return 1.
    z = x-1
    return z**3*(10+z*(-15+6*z))


def check(N, beta=.515, delta=.006):
    mu, prime, L = input_table(N)
    Q, R = N**beta, sqrt(N)/2
    assert 0 < 2*delta < beta-.5
    B,C,H,J,K,Z,AR = (zeros(N) for _ in range(7))
    lg = array('d', [0.]+[log(i) for i in range(1,N+1)])
    lo, hi = (N+4)//5, 4*N//5
    rows = range(lo,hi+1)
    for m in range(1,hi+1):
        if not mu[m]: continue
        for e in range((lo+m-1)//m,hi//m+1):
            n = m*e
            log_e,log_m,log_n = lg[e],lg[m],lg[n]
            val = mu[m]*log_e
            if m>Q:
                B[n] += val
                H[n] -= mu[m]*log_m
            elif m>R:
                C[n] += val
            else:
                AR[n] += val
            z = mu[m]*(.5*log_n-log_m)*smooth((log_m/log_n-.5)/delta)
            Z[n] += z
            if m>Q:
                J[n] += val
            else:
                J[n] += 2*z
                K[n] += z - mu[m]*.5*log_n
    def error(*values):
        return max(abs(v) for v in values)
    err = max(error(B[n]+C[n]+AR[n]-L[n],J[n]+H[n]-2*Z[n],
                    K[n]+H[n]-Z[n]) for n in rows)
    assert err < 1e-11
    assert all(B[n]==C[n]==J[n]==0. for n in rows if prime[n])
    def bilinear(F,G,lag=0):
        return fsum(F[n]*G[N-n+lag] for n in rows)/N
    def near(x): return round(x,9)
    br2 = bilinear(B,B)+bilinear(B,C)+bilinear(C,B)+bilinear(C,C)
    raw1 = bilinear(B,B)+2*bilinear(B,C)
    raw2 = bilinear(H,J)
    assert error(br2-raw1-bilinear(C,C),bilinear(Z,Z)-raw2-bilinear(K,K)) < 1e-11
    assert abs(bilinear(L,L) - (br2+2*bilinear(L,AR)-bilinear(AR,AR))) < 1e-11
    return dict(N=N, test_R_div_sqrtN=.5, actual_prime_pairs=sum(prime[n]*prime[N-n] for n in rows),
                max_abs_point_error_bound='1e-11',
                first=dict(full=near(br2), kept=near(raw1), removed=near(bilinear(C,C)),
                           shifted=near(bilinear(B,B,1)+2*bilinear(B,C,1))),
                second=dict(full=near(bilinear(Z,Z)), kept=near(raw2), removed=near(bilinear(K,K)),
                            shifted=near(bilinear(H,J,1))))


if __name__=='__main__':
    data = [check(N) for N in (16384,65536,131072,200002,524288)]
    if sys.argv[1:] == ['--verify']:
        prev = json.loads(Path(__file__).with_suffix('.json').read_text())
        for a,b in zip(data,prev):
            assert a['N']==b['N'] and a['actual_prime_pairs']==b['actual_prime_pairs']
            for name in ['first','second']:
                for key,val in a[name].items():
                    assert abs(val-b[name][key]) <= 2e-8
        assert len(data)==len(prev)
        print('ok')
    else:
        print(json.dumps(data,indent=2))
