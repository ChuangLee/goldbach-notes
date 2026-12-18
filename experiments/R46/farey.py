# R46 farey.py -- rank at the critical scale.  Vectors v_{a/q} = (e(a n/q))_{n<=N}/sqrt N, q <= Q, (a,q)=1.  Gram spectrum vs Q/sqrt N.
# Large sieve: lambda_max <= 1 + Q^2/N ; well-spaced dual: lambda_min >= 1 - Q^2/N.  Where do the true extremes sit?
# Also restricted to squarefree q (the frequencies a sieve by primes actually uses).
# RUN: tools/run-limited.sh -m 2 python3 -u experiments/R46/farey.py
import numpy as np, json, os, math
def mu2(q):
    i = 2
    while i * i <= q:
        if q % (i * i) == 0: return False
        i += 1
    return True
rows = []
for N in [int(t) for t in os.environ.get("NS", "1024,2048").split(",")]:
    n = np.arange(1, N + 1)
    for t in [float(t) for t in os.environ.get("TS", "0.5,0.7,0.85,1.0,1.2,1.5,1.8").split(",")]:
        Q = int(round(t * math.sqrt(N)))
        for kind in ("all", "squarefree"):
            fr = [(a, q) for q in range(1, Q + 1) if (kind == "all" or mu2(q)) for a in range(q) if math.gcd(a, q) == 1]
            if len(fr) > N * 1.02: continue
            x = np.array([a / q for a, q in fr]); V = np.exp(2j * np.pi * np.outer(x, n)) / math.sqrt(N)
            ev = np.linalg.eigvalsh(V @ V.conj().T)
            rows.append(dict(N=N, t=t, Q=Q, kind=kind, vectors=len(fr), ratio=len(fr) / N, lam_min=float(ev[0]), lam_max=float(ev[-1]), large_sieve_max=1 + Q * Q / N, dual_min=1 - Q * Q / N,
                             q10=float(np.quantile(ev, 0.1)), median=float(np.median(ev)), q90=float(np.quantile(ev, 0.9))))
            print(json.dumps(rows[-1]), flush=True)
json.dump(rows, open(os.path.dirname(os.path.abspath(__file__)) + ("/farey.json" if "NS" not in os.environ else "/farey-big.json"), "w"), indent=1)
