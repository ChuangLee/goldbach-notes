# R42 fp2.py -- two worlds the Weil bound cannot tell apart: F_p (p prime ~ 10^6) and F_{p^2} (p ~ 10^3).
# H = subgroup of index k in the multiplicative group, r(a) = #{(x,y) in H^2 : x+y=a}, constant on cosets.
# dev = max over cosets |r - mean| ; weil = (k-1)(k-2) sqrt(q) / k^2 (genus bound for x^k+y^k=a) ; sigma = sqrt(mean).
# RUN: tools/run-limited.sh -m 1 python3 -u experiments/R42/fp2.py
import numpy as np, json, math, os, random
random.seed(1)
def is_prime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
def pfac(n):
    out = []; i = 2
    while i * i <= n:
        if n % i == 0:
            out.append(i)
            while n % i == 0: n //= i
        i += 1
    if n > 1: out.append(n)
    return out
def divisors(n): return sorted(d for i in range(1, int(n ** .5) + 1) if n % i == 0 for d in {i, n // i})

def world_p2(p):
    q = p * p; nr = 2
    while pow(nr, (p - 1) // 2, p) == 1: nr += 1
    mul = lambda u, v: ((u[0] * v[0] + nr * u[1] * v[1]) % p, (u[0] * v[1] + u[1] * v[0]) % p)
    def pw(u, e):
        r = (1, 0)
        while e:
            if e & 1: r = mul(r, u)
            u = mul(u, u); e >>= 1
        return r
    fs = pfac(q - 1)
    while True:
        g = (random.randrange(p), random.randrange(1, p))
        if all(pw(g, (q - 1) // l) != (1, 0) for l in fs): break
    # discrete log table: lg[a*p+b] = log_g(a+b w)
    lg = np.zeros(q, np.int64); x = (1, 0)
    for j in range(q - 1):
        lg[x[0] * p + x[1]] = j; x = mul(x, g)
    return q, lg

def run_p2(p, ks):
    q, lg = world_p2(p); rows = []
    for k in ks:
        h = (q - 1) // k
        ind = (lg % k == 0).astype(np.float64); ind[0] = 0; ind = ind.reshape(p, p)
        f = np.fft.fft2(ind); r = np.rint(np.fft.ifft2(f * f).real).astype(np.int64).reshape(q)
        cos = np.zeros(k); cnt = np.zeros(k)
        np.add.at(cos, lg[1:] % k, r[1:]); np.add.at(cnt, lg[1:] % k, 1); cos /= cnt        # r per coset index
        mean = h * h / q; weil = (k - 1) * (k - 2) * math.sqrt(q) / k ** 2
        rows.append(dict(world="F_{p^2}", p=p, q=q, k=k, k_div_p_plus_1=bool((p + 1) % k == 0), theta=round(math.log(h) / math.log(q), 4), mean=mean,
                         r_H=float(cos[0]), r_min=float(cos.min()), r_max=float(cos.max()), dev_over_weil=float(np.abs(cos - mean).max() / weil),
                         dev_over_sigma=float(np.abs(cos - mean).max() / math.sqrt(mean)), neg_dev_over_weil=float((mean - cos.min()) / weil),
                         fano=float(((cos - cos.mean()) ** 2).mean() / mean), missed=int((cos == 0).sum())))
        print(json.dumps(rows[-1]), flush=True)
    return rows

def run_p(p, ks):
    fs = pfac(p - 1); g = 2
    while any(pow(g, (p - 1) // l, p) == 1 for l in fs): g += 1
    lg = np.zeros(p, np.int64); x = 1
    for j in range(p - 1): lg[x] = j; x = x * g % p
    rows = []
    for k in ks:
        if (p - 1) % k: continue
        h = (p - 1) // k; ind = (lg % k == 0).astype(np.float64); ind[0] = 0
        f = np.fft.fft(ind); r = np.rint(np.fft.ifft(f * f).real).astype(np.int64)
        cos = np.zeros(k); cnt = np.zeros(k); np.add.at(cos, lg[1:] % k, r[1:]); np.add.at(cnt, lg[1:] % k, 1); cos /= cnt
        mean = h * h / p; weil = (k - 1) * (k - 2) * math.sqrt(p) / k ** 2
        rows.append(dict(world="F_p", p=p, q=p, k=k, theta=round(math.log(h) / math.log(p), 4), mean=mean, r_H=float(cos[0]), r_min=float(cos.min()), r_max=float(cos.max()),
                         dev_over_weil=float(np.abs(cos - mean).max() / weil), dev_over_sigma=float(np.abs(cos - mean).max() / math.sqrt(mean)),
                         neg_dev_over_weil=float((mean - cos.min()) / weil), fano=float(((cos - cos.mean()) ** 2).mean() / mean), missed=int((cos == 0).sum())))
        print(json.dumps(rows[-1]), flush=True)
    return rows

rows = []
for p in (1009, 1013):                     # p+1 = 1010 = 2*5*101 ; 1014 = 2*3*13^2
    q = p * p; ks = [k for k in divisors(q - 1) if 5 <= k <= 1200]
    ks = [k for k in ks if (p + 1) % k == 0] + [k for k in ks if (p + 1) % k and (p - 1) % k and k < 400][:8] + [k for k in ks if (p - 1) % k == 0 and k > 4][:4]
    rows += run_p2(p, ks)
ksall = sorted({d["k"] for d in rows})
for p in range(1018000, 1030000):
    if is_prime(p) and sum((p - 1) % k == 0 for k in ksall) >= 6:
        rows += run_p(p, ksall); break
json.dump(rows, open(os.path.dirname(os.path.abspath(__file__)) + "/fp2.json", "w"), indent=1)
