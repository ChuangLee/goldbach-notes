# R40 adv.py -- residue-sieve worlds: A_a = {n : n != a_l (mod l) for primes l <= sqrt(N)} on [1,N].
# (1) ensemble of random worlds: last Goldbach exception.  (2) adversary picks a_l to kill a fixed N:
#     how small can the surviving pair count be pushed, relative to the mean over random a.
# RUN: tools/run-limited.sh -m 1 python3 experiments/R40/adv.py     (memory < 100 MB)
import numpy as np, json, math, os
rng = np.random.default_rng(41)

def primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.flatnonzero(s)

# ---------- (1) ensemble, growing sieve (n removed iff n = a_l mod l for some l with l^2 <= n), a_2 = 0
def ensemble(X, W):
    ps = primes(int(X ** .5)); last = []; nz = []
    for _ in range(W):
        s = np.ones(X + 1, bool); s[0] = False
        for l in ps:
            a = 0 if l == 2 else int(rng.integers(0, l)); st = l * l + ((a - l * l) % l)
            s[st::l] = False
        f = np.fft.rfft(s.astype(float), 2 * X + 2); r = np.rint(np.fft.irfft(f * f, 2 * X + 2))[: X + 1]
        N = np.arange(X + 1); z = N[(N % 2 == 0) & (N >= 4) & (r == 0)]
        last.append(int(z.max()) if len(z) else 0); nz.append(int(len(z)))
    last = np.array(last)
    return dict(X=X, worlds=W, frac_no_exception=float((last == 0).mean()), last_quantiles=[int(v) for v in np.quantile(last, [.5, .9, .99, 1])],
                mean_n_exceptions=float(np.mean(nz)))

# ---------- (2) adversary against a fixed N. unknown per prime l<=sqrt(N): class a_l. pair n<->N-n dies if n=a or n=N-a (mod l).
def kill_counts(alive_idx, N, l):
    c = np.bincount(alive_idx % l, minlength=l).astype(np.int64)
    refl = (N - np.arange(l)) % l
    both = c + c[refl]; both[refl == np.arange(l)] = c[refl == np.arange(l)]
    return both                                            # both[a] = # alive n with n=a or n=N-a

def adversary(N, order="small_first", restarts=2):
    ps = primes(int(N ** .5)); ps = ps[ps > 2]
    base = np.arange(1, N, 2) if N % 2 == 0 else np.arange(1, N)   # odd n (a_2 = 0), N even
    # random baseline
    rnd = []
    for _ in range(20):
        al = np.ones(len(base), bool)
        for l in ps:
            a = int(rng.integers(0, l)); m = base % l; al &= (m != a) & (m != (N - a) % l)
        rnd.append(al.sum())
    # class 0 (the primes' own choice): n and N-n coprime to all l <= sqrt N
    al = np.ones(len(base), bool)
    for l in ps: m = base % l; al &= (m != 0) & (m != N % l)
    zero = int(al.sum())
    best = None
    for rs in range(restarts):
        seq = list(ps) if order == "small_first" else list(ps[::-1])
        choice = {}
        alive = base.copy()
        for l in seq:                                        # greedy
            kc = kill_counts(alive, N, int(l)); top = np.flatnonzero(kc >= kc.max() - (0 if rs == 0 else 1))
            a = int(rng.choice(top)); choice[int(l)] = a
            m = alive % l; alive = alive[(m != a) & (m != (N - a) % l)]
        # local search: re-optimise one prime at a time given the others
        for sweep in range(4):
            improved = False
            for l in seq:
                l = int(l); al = np.ones(len(base), bool)
                for q, a in choice.items():
                    if q != l: m = base % q; al &= (m != a) & (m != (N - a) % q)
                rest = base[al]; kc = kill_counts(rest, N, l); a = int(np.argmax(kc))
                if kc[a] > kc[choice[l]]: choice[l] = a; improved = True
            if not improved: break
        al = np.ones(len(base), bool)
        for q, a in choice.items(): m = base % q; al &= (m != a) & (m != (N - a) % q)
        v = int(al.sum())
        if best is None or v < best: best = v
    return dict(N=N, n_primes=int(len(ps)), random_mean=float(np.mean(rnd)), class0=zero, adversary=best,
                adv_over_random=best / float(np.mean(rnd)), class0_over_random=zero / float(np.mean(rnd)))

out = {"ensemble": [ensemble(1 << 12, 1000), ensemble(1 << 14, 300)], "adversary": []}
print(json.dumps(out["ensemble"]))
for N in (210, 1024, 2310, 4096, 16384, 30030, 65536, 131072):
    o = adversary(N); out["adversary"].append(o); print(json.dumps(o), flush=True)
json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/adv.json", "w"), indent=1)
