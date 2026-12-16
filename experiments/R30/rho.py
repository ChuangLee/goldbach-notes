"""py: families for x/rev/judge.py.  Exact-type additive readings from theta series.
rho_D(n) = sum_{d|n} chi_D(d).  Jacobi: sum_{a+b=N} rho_-4(a) rho_-4(b) = (r_4(N)-2 r_2(N))/16 exactly; for general
D, D' the sum of rho_D(x) rho_D'(y) over x+y=N is a quaternary representation number: Eisenstein term plus a cusp
term of size N^(1/2+eps).  On squarefree rough n, rho_D(n) = 2^omega(n) if every prime factor splits, else 0.
pairs(R): readings rho_D(x) rho_D'(y) for |D|,|D'| <= 60.   sq(R): the same with rho^2 mixed in (k^omega weights)."""
import numpy as np
def _fund(B):
    out = [1]
    for D in range(-B, B+1):
        if D in (0, 1):
            continue
        d = abs(D); sqf = all(d % (p*p) for p in range(2, int(d**.5)+1))
        if (D % 4 == 1 and sqf) or (D % 4 == 0 and (D//4) % 4 in (2, 3) and all((d//4) % (p*p) for p in range(2, int(d**.5)+1))):
            out.append(D)
    return out
def _chi(D, p):
    if D % p == 0:
        return 0
    r = pow(D % p, (p-1)//2, p); return -1 if r == p-1 else r
def _rho(D, fs):
    v = np.ones(len(fs))
    for i, f in enumerate(fs):
        t = 1
        for p, e in f.items():
            c = 1 if D == 1 else _chi(D, p); t *= sum(c**j for j in range(e+1))
        v[i] = t
    return v
def _tab(R, B):
    Ds = _fund(B); return Ds, {D: _rho(D, R.fx) for D in Ds}, {D: _rho(D, R.fy) for D in Ds}
def pairs(R, B=60):
    Ds, X, Y = _tab(R, B); return [(f'{a},{b}', X[a]*Y[b]) for a in Ds for b in Ds]
def sq(R, B=30):
    Ds, X, Y = _tab(R, B)
    return [(f'{a},{b},{i},{j}', X[a]**i*Y[b]**j) for a in Ds for b in Ds for i in (1, 2) for j in (1, 2)]
