# x/rev/gen/R8/target.py -- round 8: anatomy of the hand-off target world on S_4 and the real-world margins of the two candidate L-pins.
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R8/target.py   -> x/rev/gen/R8/target.json
#  (a) transport: cell programs cheap_<N0>_<eps>_OL4-MLB-WZ3 (drop OL4) evaluated at N=2^16,2^18,2^20 on S_4={m=N-p: P^-(m)>N^(1/4)}:
#      real (P,C2,C3,M,L/M,C2/M) against world (mass, M_w, L_w/M_w, C2_w/M_w, E2=sum w^2/|C|, d=1 mass ratio)
#  (b) scan: T_1(N)=sum_{p<N} lam(N-p) (T1P unit kappa=|T1| log N/pi(N), T1s unit |T1|/sqrt(pi(N))) and OL4 margin -L_S/M_S, C2/M_S on sampled even N
import json, os, sys, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, "../../pred/worlds")); import led
X = 1 << 20
mf = np.zeros(X + 1, dtype=np.int32)
for i in range(2, X + 1):
    if mf[i] == 0:
        mf[i::i] = np.where(mf[i::i] == 0, i, mf[i::i])
Om = np.zeros(X + 1, dtype=np.int8)
for i in range(2, X + 1): Om[i] = Om[i // mf[i]] + 1
lam = np.where(Om % 2 == 0, 1, -1).astype(np.int64); isp = (Om == 1); pr = np.nonzero(isp)[0]
def real(N, u=4.0):
    p = pr[(pr > 2) & (pr < N - 1)]; m = N - p; S = mf[m] > N ** (1 / u); o = Om[m[S]]
    P = int((o == 1).sum()); C2 = int((o == 2).sum()); C3 = int((o >= 3).sum()); M = P + C2 + C3; L = int(lam[m[S]].sum())
    return p, m, S, dict(pi=len(p), P=P, C2=C2, C3=C3, M=M, L_over_M=round(L / M, 4), C2_over_M=round(C2 / M, 4), T1=int(lam[m].sum()))
out = dict(transport=[], scan=[])
for name in ["cheap_16384_0.1_OL4-MLB-WZ3", "cheap_65536_0.1_OL4-MLB-WZ3", "cheap_16384_0.3_OL4-MLB-WZ3"]:
    for N in [1 << 14, 1 << 16, 1 << 18, 1 << 20]:
        p, m, S, r = real(N); w = led.cellw  # cell programs are N-portable
        T = json.load(open(os.path.join(os.path.dirname(led.__file__), name + ".json")))
        if T["kind"] != "cell": continue
        ww = np.array([0.0 if isp[v] else T["w"].get(led.cellw.key(v, mf, N, T["G"]), 1.0) for v in m])
        hit = np.mean([(not isp[v]) and (led.cellw.key(v, mf, N, T["G"]) in T["w"]) for v in m[:: max(1, len(m) // 4000)]])
        o = Om[m]; Ms = ww[S].sum(); Ls = (ww[S] * lam[m[S]]).sum(); C2w = ww[S & (o == 2)].sum(); C3w = ww[S & (o >= 3)].sum()
        out["transport"].append(dict(world=name, N=N, real=r, cells_hit=round(float(hit), 3), mass_ratio=round(float(ww.sum() / len(m)), 4), cap=round(float(ww.max() - 1), 4),
            M_w=round(float(Ms), 1), rho_S=round(float(Ms / r["M"]), 4), L_w_over_M_w=round(float(Ls / Ms), 4), C2_w_over_M_w=round(float(C2w / Ms), 4), C2_w_over_C2=round(float(C2w / r["C2"]), 4),
            C3_w_over_C3=round(float(C3w / max(r["C3"], 1)), 4), E2=round(float((ww ** 2).sum() / len(m)), 4), T1_w=round(float((ww * lam[m]).sum()), 1), T1_w_kappa=round(float(abs((ww * lam[m]).sum()) * math.log(N) / len(m)), 3),
            layer_mass={int(k): round(float(ww[o == k].sum() - (o == k).sum()) / r["pi"] * len(m) / max(isp[m].sum(), 1), 3) for k in range(2, 7)}))
        print(json.dumps(out["transport"][-1]), flush=True)
for lo, hi, cnt in [(1 << 14, 1 << 16, 1500), (1 << 16, 1 << 18, 1500), (1 << 18, 1 << 20, 1500)]:
    Ns = np.unique((np.linspace(lo, hi - 2, cnt).astype(np.int64) // 2) * 2); kap = []; t1s = []; olm = []; c2 = []
    for N in Ns:
        _, _, _, r = real(int(N)); kap.append(abs(r["T1"]) * math.log(N) / r["pi"]); t1s.append(abs(r["T1"]) / math.sqrt(r["pi"])); olm.append(-r["L_over_M"]); c2.append(r["C2_over_M"])
    row = dict(window=[lo, hi], rows=len(Ns), T1P_kappa=dict(max=round(max(kap), 3), q95=round(float(np.quantile(kap, .95)), 3), median=round(float(np.median(kap)), 3), need="<2"),
               T1s_sigma=dict(max=round(max(t1s), 2), q95=round(float(np.quantile(t1s, .95)), 2), median=round(float(np.median(t1s)), 2)),
               OL4_margin=dict(min=round(min(olm), 4), median=round(float(np.median(olm)), 4), viol=int(sum(v < 0 for v in olm))), C2_over_M=dict(max=round(max(c2), 4), median=round(float(np.median(c2)), 4), need="<=.5"))
    out["scan"].append(row); print(json.dumps(row), flush=True)
json.dump(out, open(os.path.join(D, "target.json"), "w"), indent=0)
