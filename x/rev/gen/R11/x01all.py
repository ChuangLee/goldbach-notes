# [A] R11: 不加粗筛时 M, D 在真实与靶世界的值（I 型钉住的部分），与粗糙/非粗糙的拆分
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R11/x01all.py
import json, os, sys, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D0, "../../pred/worlds")); import led
X = 1 << 20
mf = np.zeros(X + 1, dtype=np.int32)
for i in range(2, X + 1):
    if mf[i] == 0:
        mf[i::i] = np.where(mf[i::i] == 0, i, mf[i::i])
        if i * i > X:
            z = np.nonzero(mf[i:] == 0)[0] + i; mf[z] = z; break
Om = np.zeros(X + 1, dtype=np.int8)
for i in range(2, X + 1): Om[i] = Om[i // mf[i]] + 1
isp = Om == 1; pr = np.nonzero(isp)[0]
out = []
for N in [1 << 16, 1 << 18, 1 << 20]:
    p = pr[(pr > 2) & (pr < N - 1)]; m = N - p; y = N ** .25; rt = N ** .5
    mid = np.zeros(len(m)); 
    for i, v in enumerate(m):
        v = int(v); c = 0
        while v > 1:
            q = int(mf[v]); v //= q
            if y < q <= rt: c += 1
        mid[i] = c
    rough = mf[m] > y
    for wn in [None, "cheap_65536_0.1_OL4-MLB-WZ3", "cheap_16384_0.3_OL4-MLB-WZ3"]:
        if wn:
            T = json.load(open(os.path.join(os.path.dirname(led.__file__), wn + ".json")))
            w = np.array([0.0 if isp[v] else T["w"].get(led.cellw.key(v, mf, N, T["G"]), 1.0) for v in m])
        else: w = np.ones(len(m))
        n = len(m)
        r = dict(N=N, world=wn or "real", M_all=round(w.sum() / n, 4), D_all=round((w * mid).sum() / n, 4), S_all=round((w * (1 - mid)).sum() / n, 4),
                 M_rough=round(w[rough].sum() / n, 4), D_rough=round((w * mid)[rough].sum() / n, 4), M_non=round(w[~rough].sum() / n, 4), D_non=round((w * mid)[~rough].sum() / n, 4))
        out.append(r); print(json.dumps(r), flush=True)
json.dump(out, open(os.path.join(D0, "x01all.json"), "w"), indent=0)
