# x/rev/pred/lib.py  --  finite predicates for the reverse condition tree (schema V1.1)
# RUN ONLY AS: tools/run-limited.sh -m 2 python3 x/rev/pred/lib.py <pred|all> [N_lo N_hi]
# Memory: sieve arrays of length N_hi+1 <= 2^19 (int32/int8/bool): < 20 MB.  Per-N work: O(pi(N)) vectors.
# World = selector c_W(m) on the reflected end m = N-p (p prime, left end kept true):
#   real      c = 1                      root true
#   liouville c = 2*[lambda(m)=+1]       parity twin, no primes
#   random    c = 2*xi_m*[m not prime]   xi iid Bernoulli(1/2), seed 1
#   rough     c = [m composite, (m,30)=1]
#   hole      c = [m not prime]          real minus exactly the prime complements
#   odd       c = 2*[lambda(m)=-1, m not prime]   (V1.2) Selberg parity twin on the prime side; upstream wheel-local-parity-countermodel
#   rough100, rough300  c = [m composite, P^-(m) > w]   (V1.2) experiments/L19-worlds ladder (gen_rough2.py), selector form
# root_W(N) = sum_p c_W(N-p) [N-p prime] > 0.   pred(N_lo,N_hi,world) -> [rows, violations, margin]
import numpy as np, sys, json, math
WORLDS = ["real", "liouville", "random", "rough", "hole", "odd", "rough100", "rough300"]
_S = {}
def sieve(X):
    if _S.get("X", 0) >= X: return _S
    mf = np.zeros(X + 1, np.int32); Om = np.zeros(X + 1, np.int8)
    for i in range(2, X + 1):
        if mf[i] == 0:
            v = mf[i::i]; v[v == 0] = i
            q = i
            while q <= X: Om[q::q] += 1; q *= i
    isp = np.zeros(X + 1, bool); isp[2:] = mf[2:] == np.arange(2, X + 1)
    lam = (1 - 2 * (Om & 1)).astype(np.int8); lam[0] = 0
    mf64 = mf.astype(np.float64); mf64[:2] = np.inf
    rng = np.random.default_rng(1)
    _S.update(X=X, mf=mf64, Om=Om, isp=isp, lam=lam, primes=np.nonzero(isp)[0], xi=rng.integers(0, 2, X + 1).astype(np.float64),
              c30=(np.gcd(np.arange(X + 1), 30) == 1))
    return _S
def ctx(N, world):
    s = _S; p = s["primes"]; p = p[(p > 2) & (p < N - 1)]; m = N - p
    if world == "real": w = np.ones(len(m))
    elif world == "liouville": w = 2.0 * (s["lam"][m] == 1)
    elif world == "random": w = 2.0 * s["xi"][m] * (~s["isp"][m])
    elif world == "rough": w = 1.0 * ((~s["isp"][m]) & s["c30"][m] & (m > 1))
    elif world == "hole": w = 1.0 * (~s["isp"][m])
    elif world == "odd": w = 2.0 * ((s["lam"][m] == -1) & (~s["isp"][m]))
    elif world.startswith("rough"): w = 1.0 * ((~s["isp"][m]) & (s["mf"][m] > int(world[5:])) & (m > 1))
    return dict(N=N, p=p, m=m, w=w, Om=s["Om"][m], lam=s["lam"][m].astype(np.float64), isp=s["isp"][m], mf=s["mf"][m])
def HL(N, central=False):
    S = 1.3203236; n = N; d = 3
    while d * d <= n:
        if n % d == 0:
            S *= (d - 1) / (d - 2)
            while n % d == 0: n //= d
        d += 2
    while n % 2 == 0: n //= 2
    if n > 2: S *= (n - 1) / (n - 2)
    return S * N / math.log(N) ** 2 * (1 / 3 if central else 1)
def cen(c): return (3 * c["p"] > c["N"]) & (3 * c["p"] < 2 * c["N"])
def sup(c, k, central): 
    s = (c["m"] > 1) & (c["mf"] ** k > c["N"])
    return s & cen(c) if central else s
def stats(c, k, central):
    s = sup(c, k, central); w = c["w"][s]; Om = c["Om"][s]
    M = w.sum(); return M, (w * c["lam"][s]).sum(), [(w * (Om == j)).sum() for j in range(6)], w, Om
# ---- predicates: return margin (holds iff > 0) or None to skip the row
def p_root(c): return (c["w"] * c["isp"]).sum() / HL(c["N"])
def p_root_central(c): return (c["w"] * c["isp"] * cen(c)).sum() / HL(c["N"], True)
def p_PI(c): return (c["w"] * c["isp"] * cen(c)).sum() / HL(c["N"], True) - 0.25
def p_hl(c): r = (c["w"] * c["isp"]).sum() / HL(c["N"]); return min(r - 0.5, 2 - r)
def p_typeI(c, theta=0.4):
    N = c["N"]; W = c["w"].sum(); E = 0.0
    if W == 0: return -1.0
    for d in range(3, int(N ** theta) + 1):
        if math.gcd(d, N) > 1: continue
        ph = sum(1 for a in range(1, d) if math.gcd(a, d) == 1) if d < 3 else _phi(d)
        E += abs(c["w"][c["m"] % d == 0].sum() - W / ph)
    return 0.5 - E / W
def _phi(d):
    r = d; n = d; q = 2
    while q * q <= n:
        if n % q == 0:
            r -= r // q
            while n % q == 0: n //= q
        q += 1
    if n > 1: r -= r // n
    return r
def p_O(c):                      # quarter-root odd mass >= half  <=>  L <= 0  (strict here)
    M, L, C, _, _ = stats(c, 4, False); return -L / M if M else None
def p_c3_4(c):
    M, L, C, _, _ = stats(c, 4, False); return 0.4993 - C[3] / M if M else None
def p_rfb_c3(c, th=0.40):        # triple-product proportion on fifth-root central support
    M, L, C, _, _ = stats(c, 5, True); return th - C[3] / M if M else None
def p_rfb_L(c, th=0.40, eps=0.02):  # one-sided Liouville on the same support: L <= (1-2th-eps) M
    M, L, C, _, _ = stats(c, 5, True); return (1 - 2 * th - eps) - L / M if M else None
def p_rfb_id(c):                 # identity value 2P/M = (M-L-2C3)/M
    M, L, C, _, _ = stats(c, 5, True); return (M - L - 2 * C[3]) / M if M else None
def p_neg(c, t=0.5):             # prime_of_negative_sum gate
    M, L, C, w, Om = stats(c, 5, True); return (-(t ** 3) * M - (w * (-t) ** Om.astype(float)).sum()) / M if M else None
def p_layer(c, t=0.5):           # prime_of_signed_budget with E = S(t)
    M, L, C, w, Om = stats(c, 5, True)
    return (t * t * C[2] - t ** 3 * (C[3] + C[5]) - (w * (-t) ** Om.astype(float)).sum()) / M if M else None
_CL = {}
def p_gc(c):                     # single-point Goldbach-Chowla, world independent
    N = c["N"]; lam = _S["lam"].astype(np.int64)
    C = int((lam[1:N] * lam[N - 1:0:-1]).sum()); return 1 - abs(C) * math.log(N) ** 0.9 / N
def p_sig14(c):                  # N = 14 mod 16: pairs p=3, N-p=11 mod 16
    if c["N"] % 16 != 14: return None
    return (c["w"] * c["isp"] * (c["p"] % 16 == 3)).sum() / HL(c["N"]) * 32
def p_sig14_nocross(c):          # M = S - C3*B - A*C11 > 0 (cross term dropped); rho = #{x,y odd, y^2+2x^2=n}
    N = c["N"]
    if N % 16 != 14: return None
    rho = _rho(_S["X"]); a = np.arange(3, N, 16); b = N - a
    ca = rho[a] - _S["isp"][a]; cb = rho[b] - _S["isp"][b] * _wsel(c, b)
    S = (rho[a] * rho[b]).sum(); return float(S - (ca * rho[b]).sum() - (rho[a] * cb).sum()) / max(S, 1)
def _wsel(c, b):
    sel = np.zeros(c["N"] + 1); sel[c["m"]] = c["w"]; return sel[b]
def _rho(X):
    if "rho" not in _CL:
        r = np.zeros(X + 1, np.int64); y = np.arange(1, int(X ** .5) + 1, 2)
        for x in range(1, int((X / 2) ** .5) + 1, 2):
            v = y * y + 2 * x * x; np.add.at(r, v[v <= X], 1)
        _CL["rho"] = r
    return _CL["rho"]
def p_zhang(c):                  # arXiv:2306.17769 Thm 4.9 first hypothesis on the world support: an isolated complement
    N = c["N"]; n = N // 2; k = (c["p"] < n) & (c["w"] > 0); m = c["m"][k]; p = c["p"][k]
    if len(m) == 0: return -1.0
    mf = _S["mf"]; cnt = {}; fac = []
    r = m.copy()
    fs = [set() for _ in m]
    while True:
        a = r > 1
        if not a.any(): break
        q = np.where(a, mf[np.where(a, r, 2)], 1).astype(np.int64)
        for i in np.nonzero(a)[0]: fs[i].add(int(q[i]))
        r = np.where(a, r // np.maximum(q, 1), r)
    for f in fs:
        for q in f: cnt[q] = cnt.get(q, 0) + 1
    iso = sum(1 for i, f in enumerate(fs) if math.gcd(int(p[i]), n) == 1 and all(cnt[q] == 1 for q in f))
    return iso / len(m) if iso else -1.0
def _tw(c, th):                  # T_d = sum_{d|m} c(m) lambda(m/d), d odd squarefree, (d,N)=1, 1<d<=N^th ; A_d = sum_{d|m} c(m)
    N = c["N"]; T = A = 0.0; lw = c["w"] * c["lam"]; lam = _S["lam"]; Om = _S["Om"]
    for d in range(3, int(N ** th) + 1, 2):
        if math.gcd(d, N) > 1 or _S["Om"][d] != _om(d): continue
        k = c["m"] % d == 0
        if not k.any(): continue
        T += abs(float(lam[d]) * lw[k].sum()); A += c["w"][k].sum()
    return T, A
def _om(d):
    k = 0; mf = _S["mf"]
    while d > 1:
        q = int(mf[d]); k += 1
        while d % q == 0: d //= q
    return k
def p_tw(c, th=0.3):             # twisted Type-I cancellation ratio at level N^th (finite proxy: ratio < 1/2)
    T, A = _tw(c, th); return 0.5 - T / A if A else None
def p_tw55(c): return p_tw(c, 0.55)
def p_t1(c):                     # d=1: |sum c(m) lambda(m)| below half the prime-count scale  W / ln N  (upstream MGC at rate 1/log)
    W = c["w"].sum(); return 0.5 - abs((c["w"] * c["lam"]).sum()) / (W / math.log(c["N"])) if W else None
def p_t2(c, th=1 / 3):           # Vaughan split on the reflected end: Lambda = Lsharp_U + Lflat, U=N^th ; margin = 1 + sum c Lflat / sum c Lsharp
    N = c["N"]; m = c["m"]; lg = np.log(np.maximum(m, 1)); sh = np.zeros(len(m)); lam = _S["lam"]
    for d in range(1, int(N ** th) + 1):
        if _S["Om"][d] != _om(d): continue
        k = m % d == 0; sh[k] += float(lam[d]) * (lg[k] - math.log(d))
    tot = (c["w"] * c["isp"] * lg).sum(); s = (c["w"] * sh).sum()
    return tot / s if s > 0 else -1.0
PRED = dict(zhang=p_zhang, tw=p_tw, tw55=p_tw55, t1=p_t1, t2=p_t2, root=p_root, root_central=p_root_central, PI=p_PI, hl=p_hl, typeI=p_typeI, O=p_O, c3_4=p_c3_4, rfb_c3=p_rfb_c3,
            rfb_L=p_rfb_L, rfb_id=p_rfb_id, neg=p_neg, layer=p_layer, gc=p_gc, sig14=p_sig14, sig14_nocross=p_sig14_nocross)
ROWS = dict(zhang=24, tw=24, tw55=12, t2=24)
def pred(name, N_lo, N_hi, world, rows=96):
    rows = ROWS.get(name, rows)
    sieve(N_hi); f = PRED[name]
    step = max(2, ((N_hi - N_lo) // rows) | 1) ; step += step & 1 == 1 and 1 or 0
    Ns = range(N_lo + (N_lo & 1), N_hi + 1, step if name not in ("sig14", "sig14_nocross") else 2)
    if name in ("sig14", "sig14_nocross"): Ns = [n for n in Ns if n % 16 == 14][:: max(1, (N_hi - N_lo) // 16 // rows)]
    n = v = 0; mg = float("inf")
    for N in Ns:
        r = f(ctx(N, world))
        if r is None: continue
        n += 1; v += not (r > 0); mg = min(mg, float(r))
    return [n, v, round(mg, 5)]
if __name__ == "__main__":
    which = sys.argv[1]; lo = int(sys.argv[2]) if len(sys.argv) > 2 else 65536; hi = int(sys.argv[3]) if len(sys.argv) > 3 else 262144
    out = {}
    for name in (PRED if which == "all" else [which]):
        out[name] = {W: pred(name, lo, hi, W) for W in WORLDS}
        print(json.dumps({name: out[name]}), flush=True)
    if which == "all": json.dump(dict(window=[lo, hi], worlds=WORLDS, res=out), open(__file__.replace("lib.py", "worlds.json"), "w"))
