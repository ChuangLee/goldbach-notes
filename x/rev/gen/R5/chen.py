# x/rev/gen/R5/chen.py -- phase diagram of the ledger cut family LED(u; th1, kappa, delta) on S_u={P^-(N-p)>N^(1/u)}, 3<u<=5:
#   P_S = (M_S - L_S)/2 - W3_S ;  M_S >= e^-gamma u f(u th1) X  (linear sieve, level th1, X = HL main term);  W3_S <= kappa J(u) X  (switching; kappa=1 truth, 2 parity limit, 6.78273257/2 [dep preprint: Wang-Zhu-Song 4.1], 4 proofs/T11);  L_S <= delta M_S (parity leaf)
#   closes iff (1-delta) e^-gamma u f(u th1)/2 > kappa J(u).   delta*(th1,kappa) = sup_u [1 - 2 kappa J(u)/(e^-gamma u f(u th1))]
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R5/chen.py        (seconds, < 100 MB)
import json, math, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); eg = math.exp(0.5772156649015329)
h = 1e-3; S = np.arange(1, 12 + h / 2, h); F = np.zeros(len(S)); f = np.zeros(len(S)); i3 = int(round(2 / h)); i1 = int(round(1 / h))
for i, s in enumerate(S):                      # (sF)'=f(s-1), (sf)'=F(s-1); F=2e^g/s (s<=3), f=0 (s<=2)
    if s <= 3 + 1e-12: F[i] = 2 * eg / s
    else: F[i] = (S[i - 1] * F[i - 1] + h * (f[i - 1 - i1] + f[i - i1]) / 2) / s
    if s <= 2 + 1e-12: f[i] = 0.0
    else: f[i] = (S[i - 1] * f[i - 1] + h * (F[i - 1 - i1] + F[i - i1]) / 2) / s
fs = lambda s: float(np.interp(s, S, f)); Fs = lambda s: float(np.interp(s, S, F))
def J(u, K=800):                               # (1/6) int int_{t1,t2,1-t1-t2>=1/u} dt1 dt2/(t1 t2 (1-t1-t2)) = ordered integral
    th = 1 / u
    if th >= 1 / 3: return 0.0
    t1 = np.linspace(th, 1 / 3, K + 1); t1 = (t1[1:] + t1[:-1]) / 2; tot = 0.0
    for a in t1:
        hi = (1 - a) / 2
        if hi <= a: continue
        t2 = np.linspace(a, hi, K + 1); t2 = (t2[1:] + t2[:-1]) / 2; tot += ((1 / (a * t2 * (1 - a - t2))).sum() * (hi - a) / K) * (1 / 3 - th) / K
    return tot
US = [round(3 + 0.05 * k, 2) for k in range(1, 41)]; Ju = {u: J(u) for u in US}
KAP = {"truth": 1.0, "parity": 2.0, "WZS[preprint]": 6.78273257 / 2, "T11": 4.0}; TH = [0.5, 0.52, 0.55, 0.585, 0.6, 0.65, 2 / 3, 0.7, 0.8, 1.0]
out = dict(check=dict(f4=round(fs(4), 5), F3=round(Fs(3), 5), f6=round(fs(6), 5), J4=round(J(4), 5), J5=round(J(5), 5), KJ4_over2=round(6.78273257 * J(4) / 2, 6)), delta_star={}, th1_min_for_OL={})
for kn, kap in KAP.items():
    row = {}
    for th in TH:
        best = (-9e9, None)
        for u in US:
            ml = u * fs(u * th) / eg
            if ml <= 0: continue
            d = 1 - 2 * kap * Ju[u] / ml
            if d > best[0]: best = (d, u)
        row["%.3f" % th] = None if best[1] is None else [round(best[0], 4), best[1], round(best[1] * fs(best[1] * th) / eg, 4), round(kap * Ju[best[1]], 4)]     # [delta*, u*, M_lower/X, W3_upper/X]
    out["delta_star"][kn] = row
    lo = None                                   # least th1 with delta*>=0 (OL at delta=0 suffices)
    for th in np.arange(0.5, 1.0001, 0.005):
        if any(u * fs(u * th) / eg > 2 * kap * Ju[u] for u in US if u * fs(u * th) > 0): lo = round(float(th), 3); break
    out["th1_min_for_OL"][kn] = lo
out["truth_L_over_M"] = "m(u)/omega(u): -0.0216 (u=4), -0.0018 (u=5) (gen/R2/alladi.json)"
json.dump(out, open(H + "/chen.json", "w"), indent=0); print(json.dumps(out))
