#!/usr/bin/env python3
# even/odd character reading at N = 2q (q prime): |psi(N,chi)|^2 per character, even vs odd. usage: eo.py q
import sys, json, math
import numpy as np
q = int(sys.argv[1]); N = 2 * q; phi = q - 1
isp = np.ones(N + 1, dtype=bool); isp[:2] = False
for p in range(2, math.isqrt(N) + 1):
    if isp[p]: isp[p * p::p] = False
assert isp[q]
fs = [f for f in range(2, q) if phi % f == 0 and isp[f]]
g = next(g for g in range(2, q) if all(pow(g, phi // f, q) != 1 for f in fs))
ind = np.zeros(q, dtype=np.int64); x = 1
for k in range(phi): ind[x] = k; x = x * g % q
pr = np.flatnonzero(isp[:N]); pr = pr[(pr > 2) & (pr != q)]
f = np.zeros(phi); np.add.at(f, ind[pr % q], np.log(pr))                 # odd residues mod 2q <-> residues mod q
psi = np.fft.fft(f); a2 = np.abs(psi) ** 2; j = np.arange(phi); ev = (j % 2 == 0) & (j > 0); od = j % 2 == 1
r = float(sum(math.log(p) * math.log(N - p) for p in pr if isp[N - p])); S2 = float((np.log(pr) ** 2).sum())
qs = [.1, .5, .9, .99]
def low(mask):   # mass carried by the 1% largest characters
    v = np.sort(a2[mask])[::-1]; return float(v[:max(1, len(v) // 100)].sum() / v.sum())
out = dict(N=N, r=round(r, 1), r_from_chars=round(float((a2[j % 2 == 0].sum() - a2[od].sum()) / phi), 1), main=round(float(a2[0] / phi), 1),
    S=round(r / N, 4), N_over_phi=round(N / phi, 4), O=round((r - a2[0] / phi) / N + math.log(2), 4),
    even_mean=round(float(a2[ev].mean() / N), 4), odd_mean=round(float(a2[od].mean() / N), 4), logN=round(math.log(N), 3),
    even_q=[round(float(v / N), 3) for v in np.quantile(a2[ev], qs)], odd_q=[round(float(v / N), 3) for v in np.quantile(a2[od], qs)],
    top1pct_mass=[round(low(ev), 4), round(low(od), 4)])
mom = lambda m, k: float((a2[m] ** k).mean() / a2[m].mean() ** k)
out['m4_even_odd'] = [round(mom(ev, 2), 4), round(mom(od, 2), 4)]; out['m6_even_odd'] = [round(mom(ev, 3), 4), round(mom(od, 3), 4)]; out['se4'] = round(math.sqrt(20 / (phi / 2)), 4)
print(json.dumps(out))
