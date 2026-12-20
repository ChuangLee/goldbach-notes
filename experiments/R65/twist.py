# R65: Goldbach count as the c=-1 member of the twisted pair family mod p,
#   G_c(2p) = sum over odd units n<2p of Lambda(n) Lambda(m),  m = odd representative of c*n mod p.
#   c=-1 gives m+n=2p. Dual side: w_k=|psi(2p,chi_k)|^2, G_{-1} = (1/phi) sum (-1)^k w_k.
# Measures (1) the law of w_k over characters, (2) dispersion D(c)=Var_p((G_c-trend)/sqrt(Poisson)) for
#   c=-a/b of growing height, (3) a shuffle control.
# RUN: tools/run-limited.sh -m 3 python3 experiments/R65/twist.py
import numpy as np, json, os, math, time
WINS = [(50000, 400), (500000, 400), (4000000, 200)]
if os.environ.get('WINS'):
    WINS = [tuple(int(y) for y in x.split(':')) for x in os.environ['WINS'].split(',')]
PAIRS = [(1,1),(1,2),(1,3),(2,3),(1,5),(3,5),(1,7),(5,7),(1,10),(7,10),(1,30),(13,30),
         (1,100),(37,100),(1,300),(131,300),(1,1000),(367,1000),(1,3000),(1307,3000)]
SHUF = [(1,1),(1,3),(13,30),(367,1000)]
NFFT = 8
rng = np.random.default_rng(65)

def lam_table(M):
    s = np.ones(M + 1, dtype=bool); s[:2] = False
    for i in range(2, int(M ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    pr = np.nonzero(s)[0]
    lam = np.zeros(M + 1)
    lam[pr] = np.log(pr)
    for q in pr[pr <= int(M ** 0.5)]:
        v = int(q) * int(q)
        while v <= M:
            lam[v] = math.log(q); v *= int(q)
    return lam, pr

def primroot(p):
    m = p - 1; fs = []; d = 2
    while d * d <= m:
        if m % d == 0:
            fs.append(d)
            while m % d == 0: m //= d
        d += 1
    if m > 1: fs.append(m)
    g = 2
    while any(pow(g, (p - 1) // f, p) == 1 for f in fs): g += 1
    return g

def powtab(g, p):
    t = np.ones(p - 1, dtype=np.int64); L = 1; gp = g % p
    while L < p - 1:
        k = min(L, p - 1 - L)
        t[L:L + k] = (t[:k] * gp) % p
        gp = (gp * gp) % p; L *= 2
    return t

out = {}
for P, NP in WINS:
    t0 = time.time()
    span = int(NP * math.log(P) * 1.6) + 1000
    lam, pr = lam_table(2 * (P + span) + 10)
    ps = pr[pr >= P][:NP]
    G = {c: [] for c in PAIRS}; PO = {c: [] for c in PAIRS}
    GS = {c: [] for c in SHUF}; POS = {c: [] for c in SHUF}
    chars = []
    for ip, p in enumerate(ps):
        p = int(p)
        n = np.arange(1, 2 * p, 2, dtype=np.int64)
        arr = lam[n].copy(); arr[(p - 1) // 2] = 0.0      # index (n-1)/2 ; n=p is not a unit
        nm = n % p
        units = np.nonzero(nm)[0]
        sh = arr.copy(); sh[units] = arr[units][rng.permutation(len(units))]
        for (a, b) in PAIRS:
            c = (-a * pow(b, -1, p)) % p
            r = (c * nm) % p
            m = np.where(r & 1, r, r + p); m[(p - 1) // 2] = 1
            idx = (m - 1) // 2
            am = arr[idx]
            sym = 2.0 if (a, b) == (1, 1) else 1.0
            G[(a, b)].append(float(arr @ am)); PO[(a, b)].append(sym * float((arr * arr) @ (am * am)))
            if (a, b) in GS:
                sm = sh[idx]
                GS[(a, b)].append(float(sh @ sm)); POS[(a, b)].append(sym * float((sh * sh) @ (sm * sm)))
        if ip < NFFT:
            g = primroot(p); t = powtab(g, p)
            rep = np.where(t & 1, t, t + p)
            a_j = arr[(rep - 1) // 2]
            w = np.abs(np.fft.fft(a_j)) ** 2
            phi = p - 1
            k = np.arange(phi)
            g1 = float(((-1.0) ** k * w).sum() / phi)
            wn = w[1:]; mu = wn.mean(); var = wn.var()
            half = np.sort(w[1:(phi + 1) // 2] / mu)
            ks = float(np.max(np.abs((1 - np.exp(-half)) - (np.arange(1, len(half) + 1) - 0.5) / len(half))))
            ev = w[2::2].mean(); od = w[1::2].mean()
            hs = (phi // 2)
            leg = float(np.corrcoef(w[1:hs], w[1 + hs:2 * hs])[0, 1]) if hs > 3 else 0.0
            chars.append({'p': p, 'G_direct': G[(1, 1)][-1], 'G_char': g1, 'mu_over_NlogN': mu / (2 * p * math.log(2 * p)),
                          'var_over_mu2': var / mu ** 2, 'skew': float(((wn - mu) ** 3).mean() / var ** 1.5),
                          'frac_gt3': float((wn > 3 * mu).mean()), 'ks_exp': ks, 'max_over_mu': float(wn.max() / mu),
                          'max_over_Nlog2': float(wn.max() / (2 * p * math.log(2 * p) ** 2)),
                          'odd_minus_even_over_N': (od - ev) / (2 * p), 'corr_legendre_twist': leg, 'p_mod4': p % 4})
    x = ps.astype(float); x = (x - x.mean()) / x.std()
    def disp(g, po):
        g = np.array(g); po = np.array(po)
        fit = np.polyval(np.polyfit(x, g, 2), x)
        d = (g - fit) / np.sqrt(po)
        return float(d.var(ddof=3)), float(g.mean() / (2 * ps.mean()))
    res = {}
    for c in PAIRS:
        D, mean = disp(G[c], PO[c]); res['%d/%d' % c] = {'D': D, 'G_over_N': mean, 'height': max(c)}
    shuf = {'%d/%d' % c: disp(GS[c], POS[c])[0] for c in SHUF}
    out[str(P)] = {'primes': [int(ps[0]), int(ps[-1])], 'count': len(ps), 'pairs': res, 'shuffle_D': shuf, 'chars': chars,
                   'sec': time.time() - t0}
    print(P, 'sec', round(time.time() - t0), flush=True)
    for c in PAIRS: print('  %d/%d' % c, 'D=%.4f' % res['%d/%d' % c]['D'], 'G/N=%.4f' % res['%d/%d' % c]['G_over_N'], flush=True)
    print('  shuffle', shuf, flush=True)
    for ch in chars[:3]: print('  ', ch, flush=True)
    json.dump(out, open(os.path.join(os.path.dirname(__file__), 'twist.json'), 'w'), indent=1)
