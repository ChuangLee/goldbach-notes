# R40 fp.py -- toy world where RH is a theorem (Weil): multiplicative subgroup H < F_p^*, index k.
# r(a) = #{(x,y) in H^2 : x+y=a}, constant on cosets aH. Measure: which cosets are missed, Fano factor of r over a != 0
# (Poisson = 1 means the k Jacobi sums on each anti-diagonal chi*psi=eta add like random phases; k means coherent).
# RUN: tools/run-limited.sh -m 1 python3 experiments/R40/fp.py      (memory < 200 MB)
import numpy as np, json, math, os

def is_prime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True

def divisors(n):
    return sorted(d for i in range(1, int(n ** .5) + 1) if n % i == 0 for d in {i, n // i})

def prim_root(p):
    fs = [q for q in divisors(p - 1) if is_prime(q)]
    g = 2
    while any(pow(g, (p - 1) // q, p) == 1 for q in fs): g += 1
    return g

cands = []
for p in range(200000, 1300000):
    if (p - 1) % 2520 == 0 and is_prime(p): cands.append((len(divisors(p - 1)), p))
cands.sort(reverse=True); ps = sorted(p for _, p in cands[:8])
rows = []
for p in ps:
    g = prim_root(p)
    for k in divisors(p - 1):
        h = (p - 1) // k; th = math.log(h) / math.log(p)
        if not (0.42 <= th <= 0.80): continue
        gk = pow(g, k, p); H = np.empty(h, np.int64); x = 1
        for j in range(h): H[j] = x; x = x * gk % p
        ind = np.zeros(p); ind[H] = 1
        f = np.fft.fft(ind); r = np.rint(np.fft.ifft(f * f).real).astype(np.int64)
        rr = r[1:]; m = h * h / p                                   # a != 0 ; mean ~ h^2/p (minus the a=0 share)
        miss = int((rr == 0).sum()) // h                             # number of missed cosets (out of k)
        rows.append(dict(p=p, k=k, h=h, theta=round(th, 4), mean=float(rr.mean()), m_over_logk=m / math.log(k),
                         missed_cosets=miss, poisson_pred=k * math.exp(-rr.mean()), fano=float(rr.var() / rr.mean()),
                         min=int(rr.min()), minus1_in_H=bool(h % 2 == 0)))
rows.sort(key=lambda d: d["theta"])
for d in rows: print(json.dumps(d))
ok = [d for d in rows if d["missed_cosets"] > 0]
summ = dict(primes=ps, n=len(rows), max_theta_with_miss=max(d["theta"] for d in ok), max_m_over_logk_with_miss=max(d["m_over_logk"] for d in ok),
            min_theta_without_miss=min(d["theta"] for d in rows if d["missed_cosets"] == 0),
            fano_median=float(np.median([d["fano"] for d in rows])), fano_range=[min(d["fano"] for d in rows), max(d["fano"] for d in rows)])
print(json.dumps(summ))
json.dump(dict(summary=summ, rows=rows), open(os.path.dirname(os.path.abspath(__file__)) + "/fp.json", "w"), indent=1)
