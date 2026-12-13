# [A] R15: TRF 世界 = 素数去掉 R_z = {q 素: lpf(N-q) > z}。两种读法：
#  (a) 账本：w = 1_{非 z-粗}；d=1 行偏差 / 容差，去掉的密度。
#  (b) G 卡提升：把 R_z 中素数改标为「合数样」(u=1)，重读 G10 三行与恒等式。
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R15/trf.py <logN> -> x/rev/gen/R15/trf_<logN>.json
import sys, os, json, re, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D0, "..", "R10", "lines.py"), encoding="utf-8").read()
src = src.split("if __name__")[0] if "if __name__" in src else src[:src.index("\nfor ")] if "\nfor N" in src else src
src = src.replace("    u=om.astype(np.int64)-1\n", "    u=om.astype(np.int64)-1\n    if HOOK is not None: u=HOOK(u,om,big,isp,N)\n"); assert "HOOK" in src
ns = {"HOOK": None}; exec(compile(src.split("\nrun(")[0], "lines", "exec"), ns)
K = int(sys.argv[1]); N = 1 << K; out = {"N": N, "real": None, "worlds": []}
keys = lambda o: {k: (round(v, 4) if isinstance(v, float) else v) for k, v in o.items()}
ns["HOOK"] = None; out["real"] = keys(ns["run"](N))
om, big, isp = ns["sieve"](N)
lpf = np.zeros(N + 1, np.int64)
for p in range(2, N + 1):
    if isp[p]:
        s = lpf[p::p]; s[s == 0] = p
pr = np.nonzero(isp)[0]; pr = pr[(pr > 2) & (pr < N - 1)]
for zt in [0.125, 0.25, 0.5]:
    z = N ** zt; R = pr[lpf[N - pr] > z]
    def hook(u, om, big, isp, N, R=R):
        u = u.copy(); u[R] = 1; return u
    ns["HOOK"] = hook; o = keys(ns["run"](N))
    out["worlds"].append({"z": zt, "removed": int(len(R)), "density_removed": round(len(R) / len(pr), 4), "row1_dev_over_tol": round(len(R) / len(pr) ** .5, 2), "G10": o})
    print(json.dumps(out["worlds"][-1], ensure_ascii=False)[:900], flush=True)
print(json.dumps(out["real"], ensure_ascii=False)[:700])
json.dump(out, open(os.path.join(D0, "trf_%d.json" % K), "w"), ensure_ascii=False, indent=0)
