# [A] R11: [B] x/kg X01 的读数 M, D, E, T_theta, S_theta 在 S_4 上的真实值与靶世界值
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R11/x01.py -> x/rev/gen/R11/x01.json
import json, os, sys, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D0, "../../pred/worlds")); import led
X = 1 << 22
mf = np.zeros(X + 1, dtype=np.int32)
for i in range(2, X + 1):
    if mf[i] == 0:
        mf[i::i] = np.where(mf[i::i] == 0, i, mf[i::i])
        if i * i > X:
            z = np.nonzero(mf[i:] == 0)[0] + i; mf[z] = z; break
Om = np.zeros(X + 1, dtype=np.int8)
for i in range(2, X + 1): Om[i] = Om[i // mf[i]] + 1
isp = Om == 1; pr = np.nonzero(isp)[0]
TH = [0.5, 0.52, 33/64, 0.55, 0.58, 0.6, 0.62, 0.64, 2/3]
def fac(v):
    f = []
    while v > 1: f.append(int(mf[v])); v //= int(mf[v])
    return f
def run(N, world=None):
    p = pr[(pr > 2) & (pr < N - 1)]; m = N - p; y = N ** .25; rt = N ** .5
    S = mf[m] > y; ms = m[S]
    if world:
        T = json.load(open(os.path.join(os.path.dirname(led.__file__), world + ".json")))
        w = np.array([0.0 if isp[v] else T["w"].get(led.cellw.key(v, mf, N, T["G"]), 1.0) for v in ms])
    else: w = np.ones(len(ms))
    C = [0.0] * 4; E = 0.0; Dv = 0.0; Tt = {t: 0.0 for t in TH}; qr3 = []
    for v, ww in zip(ms, w):
        if ww == 0: continue
        f = fac(int(v)); k = len(f); C[min(k, 3)] += ww
        small = sum(1 for q in f if q <= rt); Dv += ww * small
        if k == 1 and small: E += ww
        if k == 2 and small == 2: E += ww
        if k == 3:
            lg = math.log(f[0] * f[1]) / math.log(N)
            for t in TH:
                if lg <= t: Tt[t] += ww
    M = C[1] + C[2] + C[3]
    return dict(N=N, world=world or "real", M=round(M, 1), C1=round(C[1] / M, 4), C2=round(C[2] / M, 4), C3=round(C[3] / M, 4), E=round(E / M, 5), D=round(Dv / M, 4),
                check=round((Dv - C[2] - 3 * C[3] - E) / M, 6), MminusD=round((M - Dv) / M, 4),
                T={round(t, 4): round(Tt[t] / M, 4) for t in TH}, S={round(t, 4): round((M - Dv + 2 * Tt[t]) / M, 4) for t in TH}), M
out = []
for N in [1 << 16, 1 << 18, 1 << 20, 1 << 22]:
    r, Mr = run(N); out.append(r); print(json.dumps(r), flush=True)
    for wn in ["cheap_65536_0.1_OL4-MLB-WZ3", "cheap_16384_0.3_OL4-MLB-WZ3"]:
        r2, Mw = run(N, wn); r2["M_w/M"] = round(Mw / Mr, 4); out.append(r2); print(json.dumps(r2), flush=True)
json.dump(out, open(os.path.join(D0, "x01.json"), "w"), indent=0)
