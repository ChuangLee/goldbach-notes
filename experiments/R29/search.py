"""R29: is there a low-conductor sign that follows lambda(N-p)?
rows   y = N-p, p prime, 3 <= p <= N-3.  target lambda(y).
family base = Legendre symbols (y/q), odd primes q <= N^0.45, plus chi_-4, chi_8, chi_-8; all products of <= 3.
       classes: residues mod M for every M <= N^0.45 (covers every character, real or not, of modulus M).
null   the same statistics with lambda shuffled over the rows (20 shuffles for <=2, 3 for triples).
power  a planted target: product of three base characters, flipped on a fraction so that its z is 8.
Memory: rows x base int8 plus one float32 copy, under 0.2G at N=4e6."""
import sys, math, json
import numpy as np
N = int(sys.argv[1]); rng = np.random.default_rng(7)
spf = np.zeros(N+1, np.int32)
for p in range(2, N+1):
    if spf[p] == 0:
        spf[p::p][spf[p::p] == 0] = p
isp = spf == np.arange(N+1); isp[:2] = False
lam = np.ones(N+1, np.int8)
for p in np.nonzero(isp)[0]:
    q = int(p)
    while q <= N:
        lam[q::q] *= -1; q *= p
ps = np.nonzero(isp)[0]; ps = ps[(ps >= 3) & (ps <= N-3)]
y = N-ps; t = lam[y].astype(np.float32); n = len(y)
D = int(N**0.45); qs = [int(q) for q in np.nonzero(isp[:D+1])[0] if q > 2]
cols, names = [], []
for q in qs:
    tab = -np.ones(q, np.int8); tab[(np.arange(1, q)**2) % q] = 1; tab[0] = 0
    cols.append(tab[y % q]); names.append(str(q))
m8 = y % 8
cols += [np.where(m8 % 4 == 1, 1, -1).astype(np.int8), np.where((m8 == 1) | (m8 == 7), 1, -1).astype(np.int8),
         np.where((m8 == 1) | (m8 == 3), 1, -1).astype(np.int8)]
names += ['-4', '8', '-8']
X = np.stack(cols, 1).astype(np.float32); B = X.shape[1]

def stats(t, triples=True):
    s1 = X.T@t; s2 = X.T@(X*t[:, None])
    r = {'z1': float(np.abs(s1).max()/math.sqrt(n)), 'z2': float(np.abs(np.triu(s2, 1)).max()/math.sqrt(n))}
    if triples:
        best = (0.0, None)
        for k in range(B):
            c = np.abs(X[:, :k].T@(X[:, :k]*(t*X[:, k])[:, None])) if k > 1 else np.zeros((1, 1))
            c = np.triu(c, 1); v = float(c.max())
            if v > best[0]:
                i, j = np.unravel_index(int(c.argmax()), c.shape); best = (v, (names[i], names[j], names[k]))
        r['z3'] = best[0]/math.sqrt(n); r['top3'] = best[1]
    return r

def classes(t):
    best = (0.0, 0)
    for M in range(2, D+1):
        a = y % M; cnt = np.bincount(a, minlength=M); S = np.bincount(a, weights=t, minlength=M)
        ok = cnt > 0; dof = int(ok.sum()); z = (float((S[ok]**2/cnt[ok]).sum())-dof)/math.sqrt(2*dof)
        if z > best[0]:
            best = (z, M)
    return best

out = {'N': N, 'rows': n, 'base': B, 'conductor_cap': D, 'tests': {'1': B, '2': B*(B-1)//2, '3': B*(B-1)*(B-2)//6},
       'mean_lambda_z': round(float(t.sum())/math.sqrt(n), 3)}
real = stats(t); out['real'] = {k: (round(v, 3) if isinstance(v, float) else v) for k, v in real.items()}
zc = classes(t); out['real']['class_z'] = round(zc[0], 3); out['real']['class_M'] = zc[1]
nul = {'z1': [], 'z2': [], 'z3': [], 'class_z': []}
for i in range(20):
    u = rng.permutation(t); s = stats(u, triples=i < 3)
    for k in ('z1', 'z2'):
        nul[k].append(s[k])
    if i < 3:
        nul['z3'].append(s['z3'])
    if i < 5:
        nul['class_z'].append(classes(u)[0])
out['null'] = {k: [round(min(v), 3), round(max(v), 3)] for k, v in nul.items()}
i, j, k = 5, B//2, B-4
pl = X[:, i]*X[:, j]*X[:, k]; flip = rng.random(n) > 0.5+4/math.sqrt(n); u = np.where(flip, -pl, pl).astype(np.float32); u[u == 0] = 1
s = stats(u); out['planted'] = {'chars': [names[i], names[j], names[k]], 'z3': round(s['z3'], 3), 'top3': s['top3']}
print(json.dumps(out, ensure_ascii=False))
