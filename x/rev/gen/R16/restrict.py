# [A] R16: 限制下的塌缩率。把 n 限制到 mod P=prod p<=z 的剩余类（「随机限制」），读函数方差里被剩余类解释的比例 R2，
#   以及扣掉该部分后在 I 型读头（d<=D 的整除行，d 与 P 互素）上的可见比例。RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R16/restrict.py 18
import sys, json, os, numpy as np
K = int(sys.argv[1]); N = 1 << K; n = np.arange(N + 1)
lpf = np.zeros(N + 1, np.int64); Om = np.zeros(N + 1, np.int64)
for p in range(2, N + 1):
    if lpf[p] == 0:
        s = lpf[p::p]; s[s == 0] = p; q = p
        while q <= N: Om[q::q] += 1; q *= p
isp = (lpf == n) & (n > 1); lam = (-1.0) ** Om; rough = lambda y: (lpf > y) & (n > 1)
y = N ** .25; R4 = rough(y)
F = {"1_P": isp.astype(float), "lambda": lam, "1_rough(N^1/4)": R4.astype(float), "lambda*1_rough": lam * R4, "1_P - 1_E2 on rough": np.where(R4, np.where(Om == 1, 1.0, np.where(Om == 2, -1.0, 0.0)), 0.0),
     "1_P(N-n)": np.concatenate([isp[::-1][:N], [0]]).astype(float), "II: 1[n=kl, k in (N^.2,N^.3], l prime]": None}
c = np.zeros(N + 1)
for k in range(int(N ** .2) + 1, int(N ** .3) + 1):
    m = np.arange(k, N + 1, k); c[m] += isp[m // k]
F["II: 1[n=kl, k in (N^.2,N^.3], l prime]"] = (c > 0).astype(float)
out = {"N": N, "rows": []}
for name, f in F.items():
    f = f[2:N]; idx = n[2:N]; row = {"f": name}
    for z, P in ((7, 210), (11, 2310)):
        cls = idx % P; cnt = np.bincount(cls, minlength=P); mean = np.bincount(cls, weights=f, minlength=P) / np.maximum(cnt, 1); g = f - mean[cls]
        r2 = 1 - g.var() / f.var(); floor = (P - 1) / len(f)
        # I 型读头：d<=sqrt N、与 P 互素的整除行对残差 g 的相关平方和 / 残差能量（Bessel 型）
        D = int(N ** .5); vis = 0.0
        for d in range(2, D + 1):
            if np.gcd(d, P) == 1 and lpf[d] == d:
                h = (idx % d == 0) - 1.0 / d; vis += (g @ h) ** 2 / (h @ h)
        row["z=%d" % z] = dict(R2=round(float(r2), 4), floor=round(floor, 4), typeI_visible_of_residual=round(float(vis / (g @ g)), 4))
    out["rows"].append(row); print(json.dumps(row, ensure_ascii=False), flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "restrict_%d.json" % K), "w"), ensure_ascii=False, indent=0)
