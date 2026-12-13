# [A] R18: glift of the half-parity world: primes p with lambda(N-p) = -1 relabelled composite-like. usage: par.py K
import sys, os, json, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D0, "..", "R10", "lines.py"), encoding="utf-8").read()
src = src.replace("    u=om.astype(np.int64)-1\n", "    u=om.astype(np.int64)-1\n    if HOOK is not None: u=HOOK(u,om,big,isp,N)\n"); assert "HOOK" in src
ns = {"HOOK": None}; exec(compile(src.split("\nrun(")[0], "lines", "exec"), ns)
K = int(sys.argv[1]); N = 1 << K; keys = lambda o: {k: (round(v, 4) if isinstance(v, float) else v) for k, v in o.items() if not k.startswith("e_p")}
out = {"N": N, "real": keys(ns["run"](N))}
om, big, isp = ns["sieve"](N); pr = np.nonzero(isp)[0]; pr = pr[(pr > 2) & (pr < N - 1)]
Om = np.zeros(N + 1, np.int64)
for p in np.nonzero(isp)[0]:
    q = int(p)
    while q <= N: Om[q::q] += 1; q *= int(p)
for name, sign in (("odd_removed", 1), ("even_removed", 0)):
    R = pr[Om[N - pr] % 2 == sign]
    def hook(u, om, big, isp, N, R=R):
        u = u.copy(); u[R] = 1; return u
    ns["HOOK"] = hook; out[name] = dict(removed=round(len(R) / len(pr), 4), **keys(ns["run"](N)))
print(json.dumps(out, ensure_ascii=False)); json.dump(out, open(os.path.join(D0, "par_%d.json" % K), "w"), ensure_ascii=False)
