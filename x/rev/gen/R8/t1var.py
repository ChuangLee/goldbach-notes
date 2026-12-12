# x/rev/gen/R8/t1var.py -- z(N)=T_1(N)/sqrt(pi(N)), T_1=sum_{p<N} lam(N-p): variance by residue class of N, against the singular series.
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R8/t1var.py -> x/rev/gen/R8/t1var.json
import json, os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); X = 1 << 20
mf = np.zeros(X + 1, dtype=np.int32)
for i in range(2, X + 1):
    if mf[i] == 0: mf[i::i] = np.where(mf[i::i] == 0, i, mf[i::i])
Om = np.zeros(X + 1, dtype=np.int8)
for i in range(2, X + 1): Om[i] = Om[i // mf[i]] + 1
lam = np.where(Om % 2 == 0, 1, -1).astype(np.int64); pr = np.nonzero(Om == 1)[0]; pr = pr[pr > 2]
def S(N):
    s = 1.0; n = N
    for q in (3, 5, 7, 11, 13):
        if n % q == 0: s *= (q - 1) / (q - 2)
    return s
rows = []
for N in np.unique((np.linspace(1 << 16, (1 << 20) - 2, 6000).astype(np.int64) // 2) * 2):
    p = pr[pr < N - 1]; t = int(lam[N - p].sum()); rows.append((int(N), t / math.sqrt(len(p)), S(int(N)), len(p)))
R = np.array(rows); z = R[:, 1]; s = R[:, 2]
out = dict(rows=len(R), var=round(float(z.var()), 3), mean=round(float(z.mean()), 3), by_class={})
for name, mask in [("3|N", R[:, 0] % 3 == 0), ("3!|N", R[:, 0] % 3 != 0), ("5|N", R[:, 0] % 5 == 0), ("15|N", R[:, 0] % 15 == 0), ("105|N", R[:, 0] % 105 == 0), ("(N,105)=1", s == 1.0)]:
    if mask.sum() > 5: out["by_class"][name] = dict(n=int(mask.sum()), mean=round(float(z[mask].mean()), 3), var=round(float(z[mask].var()), 3), S=round(float(s[mask].mean()), 3))
out["corr_z2_S"] = round(float(np.corrcoef(z * z, s)[0, 1]), 3); out["corr_z_S"] = round(float(np.corrcoef(z, s)[0, 1]), 3)
out["fit_var_vs_S"] = [round(float(v), 3) for v in np.polyfit(s, z * z, 1)]
top = R[np.argsort(-np.abs(z))[:8]]; out["top"] = [[int(a), round(float(b), 2), round(float(c), 3)] for a, b, c, _ in top]
h = len(R) // 2; out["var_halves"] = [round(float(z[:h].var()), 3), round(float(z[h:].var()), 3)]
json.dump(out, open(os.path.join(D, "t1var.json"), "w"), indent=0); print(json.dumps(out))
