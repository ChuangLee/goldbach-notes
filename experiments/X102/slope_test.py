"""Finite row checks of (2), (6), (7), (8) in SLOPE.md before taking limits."""
from math import fsum, log, sqrt
from pathlib import Path
import json, sys

from nonempty import input_table, smooth, zeros


def check(N, h=.005, q=.515):
    mu, prime, _ = input_table(N)
    lo, hi = (N+4)//5, 4*N//5
    rows = range(lo, hi+1)
    lg = [0.] + [log(i) for i in range(1, N+1)]
    A0, At, As, Y, Ah, Aw, Bh, Bw, Psi, Price, U, W, X0, Y0, Z, Wbase = (zeros(N) for _ in range(16))
    Q, R = N**q, sqrt(N)/4
    assert Q > sqrt(N) and R < sqrt(lo) and N/Q > R
    for m in range(1, hi+1):
        if not mu[m]:
            continue
        for a in range((lo+m-1)//m, hi//m+1):
            n = a*m
            if not mu[n]:
                continue
            t, s = lg[m]/lg[n], lg[a]/lg[n]
            z = mu[m]
            A0[n] += z*max(.5-t, 0.)
            At[n] += z*max(.5+h-t, 0.)
            As[n] += z*max(.5-h-t, 0.)
            Psi[n] += z*max(1-abs(t-.5)/h, 0.)
            Aw[n] += z*(1-t)*(1-smooth((t-.5)/.007))
            X0[n] += z*lg[a]*(m<=Q)
            Y0[n] += z*(max(lg[n]-2*lg[m], 0.) + (m<=R)*lg[m])
            if m>Q:
                U[n] += z*lg[a]
            if 1 < a < m:
                f = s if s<=.5-h else (.5-h)*(.5-s)/h
                fw = s*smooth((.5-s)/.007)
                eq = mu[m]==mu[a]
                weight = 2*f-fw+4*eq*(s-f)
                assert weight >= -1e-11
                Bh[n] += z*f
                Bw[n] += z*fw
                Price[n] += z*weight
                Wbase[n] += z*lg[a]
                W[n] += z*lg[a]*((a<=R) + 2*(a>R)*eq)
    error = 0.
    for n in rows:
        if not mu[n]:
            continue
        Z[n] = prime[n]*lg[n]
        Ah[n] = (.5*At[n]-(.5-h)*A0[n])/h
        Y[n] = ((1+2*h)*A0[n]-As[n])/(2*h)
        error = max(error, *(abs(v) for v in (
            Psi[n]-(At[n]-2*A0[n]+As[n])/h,
            Bh[n]+Ah[n]-prime[n],
            Bw[n]+Aw[n]-prime[n],
            Price[n]-(2*Bh[n]-Bw[n]+Psi[n]),
            Price[n]-(2*(prime[n]-Y[n])-Bw[n]),
            X0[n]+U[n]-Z[n], Y0[n]+W[n]-Z[n])))
        if mu[n]<0:
            error = max(error,abs(Psi[n]))
        if prime[n]:
            assert Price[n]==Bw[n]==U[n]==W[n]==0.
    assert error<1e-10
    def cp(A,B,lag=0):
        return fsum(A[x]*B[N-x+lag] for x in rows)
    def evaluate(P, A, B, C, D, E):
        raw = cp(B,C)
        cal = 2*cp(P,D) - 2*cp(A,D) + cp(A,A)
        target = cp(P,P)
        assert abs(target-raw-cal) < 1e-10*N
        return dict(target=round(target/N,10), price=round(raw/N,10),
                    calibration=round(cal/N,10),
                    shifted=round(cp(B,C,1)/N,10), missing_bit=round(cp(B,E)/N,10))
    smooth_result = evaluate(prime, Aw, Bw, Price, Y, [p-v for p,v in zip(Price,Psi)])
    sharp_result = evaluate(Z, X0, U, [2*w-u for w,u in zip(W,U)], Y0, [2*w-u for w,u in zip(Wbase,U)])
    # The exact finite version of (2) includes its short calibration terms.
    assert abs(cp(prime,prime)-cp(Bh,Bh)-cp(prime,Psi)-2*cp(prime,Y)+cp(Ah,Ah))<1e-10*N
    return dict(N=N, h=h, q=q, R_ratio=.25, squarefree_only=True, rough_cutoff=1,
                max_row_error_under=1e-10, smooth=smooth_result, sharp=sharp_result)


if __name__=='__main__':
    data = [check(N) for N in (8192, 131072, 200002, 262144)]
    if sys.argv[1:] == ['--verify']:
        assert json.loads(Path(__file__).with_suffix('.json').read_text())==data
        print('ok')
    else:
        print(json.dumps(data,indent=2))
