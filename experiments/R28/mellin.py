"""R28: the Mellin pairing for the parity direction.
twist = sum_{m,n} lam(m)lam(n) [N-mn prime] = integral of A(t)B(t)F(t) against a kernel.
(a) flatness of A(t)=sum_{m~M} lam(m) m^{-it}: sup and rms over |t|<=N, in units of sqrt(M)
(b) the part of f(k)=[N-k prime] that a level-Q object sees: f_Q = c * Lambda_Q(N-k),
    Lambda_Q(n)=sum_{q<=Q} mu(q) c_q(n)/phi(q); residual mass 1-<f,L>^2/(|f|^2|L|^2) against 1-theta
(c) twist on f, on f_Q, on f-f_Q, each in units of the mass of f over the box
Memory: a few arrays of length N. Run through tools/run-limited.sh."""
import sys, math, json
import numpy as np
N = int(sys.argv[1]); out = {'N': N}
spf = np.zeros(N+1, np.int32)
for p in range(2, N+1):
    if spf[p] == 0:
        spf[p::p][spf[p::p] == 0] = p
isp = (spf == np.arange(N+1)); isp[:2] = False
lam = np.ones(N+1); mu = np.ones(N+1); phi = np.arange(N+1, dtype=float)
for p in np.nonzero(isp)[0]:
    q = p
    while q <= N:
        lam[q::q] *= -1; q *= p
    mu[p::p] *= -1; mu[p*p::p*p] = 0; phi[p::p] *= (1-1/p)
k = np.arange(N//4, N); f = isp[N-k].astype(float)
# (a)
M = int(N**0.5); m = np.arange(M, 2*M); rng = np.random.default_rng(1)
ts = rng.uniform(1, N, 4000)
A = (lam[m][None, :]*np.exp(-1j*np.outer(ts, np.log(m)))).sum(1)
R = (rng.choice([-1, 1], len(m))[None, :]*np.exp(-1j*np.outer(ts, np.log(m)))).sum(1)
out['flat'] = {'M': M, 'rms_lam': round(float(np.sqrt(np.mean(abs(A)**2))/math.sqrt(M)), 3),
               'sup_lam': round(float(abs(A).max()/math.sqrt(M)), 3), 'sup_random': round(float(abs(R).max()/math.sqrt(M)), 3)}
# (b),(c)
ms = np.arange(M, 2*M); c = np.zeros(N+1)
for mm in ms:
    n = np.arange(N//(4*mm), N//(2*mm)+1); n = n[(mm*n >= N//4) & (mm*n < N)]
    np.add.at(c, mm*n, lam[mm]*lam[n])
ck = c[k]; d = np.zeros(N+1)
for mm in ms:
    n = np.arange(N//(4*mm), N//(2*mm)+1); n = n[(mm*n >= N//4) & (mm*n < N)]
    np.add.at(d, mm*n, 1.0)
dk = d[k]; mass = float(dk@f); out['twist_f'] = round(float(ck@f)/mass, 5); out['twist_noise'] = round(1/math.sqrt(mass), 5)
res = []
y = N-k
for th in (0.1, 0.2, 0.3, 0.4, 0.5):
    Q = int(N**th); L = np.zeros(len(k))
    for q in range(1, Q+1):
        if mu[q] == 0:
            continue
        g = np.gcd(q, y); r = q//g
        L += mu[q]/phi[q]*mu[r]*phi[q]/phi[r]
    coef = float(f@L)/float(L@L); fQ = coef*L; rest = f-fQ
    res.append({'theta': th, 'Q': Q, 'residual_mass': round(float(rest@rest)/float(f@f), 4), 'one_minus_theta': round(1-th, 2),
                'twist_fQ': round(float(ck@fQ)/mass, 5), 'twist_rest': round(float(ck@rest)/mass, 5),
                'cauchy_rest': round(float(np.sqrt((ck@ck)*(rest@rest)))/mass, 3)})
out['levels'] = res
print(json.dumps(out))
