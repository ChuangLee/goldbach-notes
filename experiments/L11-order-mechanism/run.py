#!/usr/bin/env python3
"""L11: 消失择一的生成机制 —— 赋值/序 的检验。
对 Z/M 的 Fourier 矩阵 (zeta^{rs})，r in R, s in S：
 (1) 零子式集合（两个 ~2^31 的素数 q = 1 mod M 上同时为零才判零；总数与 T25 精确穷举比对）。
 (2) delta_p(S) = v_p( prod_{i<j}(s_j-s_i) / prod_{j<k} j! )  (= v_p(dim V_lambda(S))，Weyl 维数公式)。
     命题 B'：若 R 落在 p-Sylow 子群的一个陪集里且 delta_p(S)=0，则子式非零。逐对检验。
 (3) 素数幂 M：S 对所有 R 非奇异  <=>  delta_p(S)=0（Osgood-Siripuram-Wu 定理 4 的 (iii)<=>mu 与 p 互素）。
 (4) 障碍的量：按 delta_p(S) 分组，统计奇异 R 的平均个数。
只用 numpy。零判定是概率性的（[数值证据]），总数与 T25 的分圆精确结果一致时可信。
"""
import itertools, sys, math
import numpy as np
from collections import defaultdict

T25 = {2:0,3:0,4:4,5:0,6:120,7:0,8:1396,9:3420,10:20480,11:0,12:477688}

def is_prime(n):
    if n < 2: return False
    i = 2
    while i*i <= n:
        if n % i == 0: return False
        i += 1
    return True

def find_primes(M, count=2, start=2**31-1):
    out = []; q = start - (start % M) + 1
    while len(out) < count:
        if q < 2**31 and is_prime(q): out.append(q)
        q -= M
    return out

def root_of_order(M, q):
    fac = [p for p in range(2, M+1) if M % p == 0 and is_prime(p)]
    for g in range(2, 1000):
        z = pow(g, (q-1)//M, q)
        if all(pow(z, M//p, q) != 1 for p in fac): return z
    raise RuntimeError

def det_zero_batch(A, q):
    """A: (n,k,k) int64 mod q. 返回 bool(n)：行列式是否为 0 mod q。无除法消元。"""
    A = A.copy(); n, k, _ = A.shape
    zero = np.zeros(n, dtype=bool); idx = np.arange(n)
    for c in range(k):
        col = A[:, c:, c] != 0
        has = col.any(axis=1); zero |= ~has
        piv = col.argmax(axis=1) + c
        rowc = A[idx, c, :].copy(); A[idx, c, :] = A[idx, piv, :]; A[idx, piv, :] = rowc
        p = A[:, c, c].copy()
        for r in range(c+1, k):
            f = A[:, r, c].copy()
            A[:, r, :] = (A[:, r, :] * p[:, None] - A[:, c, :] * f[:, None]) % q
    return zero

def vp(n, p):
    n = abs(n); v = 0
    while n % p == 0: n //= p; v += 1
    return v

def delta(S, p):
    k = len(S); num = 1
    for i in range(k):
        for j in range(i+1, k): num *= (S[j]-S[i])
    den = 1
    for j in range(k): den *= math.factorial(j)
    assert num % den == 0
    return vp(num // den, p)

def run(M):
    qs = find_primes(M); zs = [root_of_order(M, q) for q in qs]
    tabs = [np.array([[pow(z, (r*s) % M, q) for s in range(M)] for r in range(M)], dtype=np.int64) for z, q in zip(zs, qs)]
    primes = [p for p in range(2, M+1) if M % p == 0 and is_prime(p)]
    total_zero = 0
    viol_B = 0; tested_B = 0
    sing_count = {}          # S -> number of singular R
    zero_pairs_delta = defaultdict(int)
    for k in range(1, M):
        combos = list(itertools.combinations(range(M), k)); C = np.array(combos, dtype=np.int64); n = len(combos)
        d = {p: np.array([delta(S, p) for S in combos]) for p in primes}
        # R 是否落在 p-Sylow 子群（阶 p^a，生成元 M/p^a）的一个陪集里
        incoset = {}
        for p in primes:
            pa = p**vp(M, p); m = M // pa
            incoset[p] = np.array([len({r % m for r in R}) == 1 for R in combos])
        cnt = np.zeros(n, dtype=np.int64)
        chunk = max(1, 200000 // n)
        for a in range(0, n, chunk):
            Rs = C[a:a+chunk]
            zq = []
            for tab, q in zip(tabs, qs):
                A = tab[Rs[:, None, :, None], C[None, :, None, :]].reshape(-1, k, k)
                zq.append(det_zero_batch(A, q))
            z = (zq[0] & zq[1]).reshape(len(Rs), n)
            total_zero += int(z.sum()); cnt += z.sum(axis=0)
            for p in primes:
                # 命题 B'：R 在 p-陪集里 且 delta_p(S)=0  => 非零
                mask = incoset[p][a:a+chunk][:, None] & (d[p] == 0)[None, :]
                tested_B += int(mask.sum()); viol_B += int((mask & z).sum())
            if len(primes) == 1:
                p = primes[0]; ri, si = np.nonzero(z)
                for x, y in zip(d[p][a + ri], d[p][si]): zero_pairs_delta[(int(x), int(y))] += 1
        for i, S in enumerate(combos): sing_count[S] = (int(cnt[i]), {p: int(d[p][i]) for p in primes})
    print(f"M={M}: 零子式 {total_zero}（T25 精确值 {T25.get(M)}，{'一致' if T25.get(M)==total_zero else '不一致!'}）")
    print(f"   命题 B' 检验：适用的 (R,S) 对 {tested_B} 个，其中为零的 {viol_B} 个")
    univ = [S for S, (c, _) in sing_count.items() if c == 0]
    allp0 = [S for S, (c, dd) in sing_count.items() if all(v == 0 for v in dd.values())]
    anyp0 = [S for S, (c, dd) in sing_count.items() if any(v == 0 for v in dd.values())]
    print(f"   列集 S 共 {len(sing_count)}；对所有 R 非奇异的 {len(univ)}；全部 p|M 的 delta_p=0 的 {len(allp0)}；某个 delta_p=0 的 {len(anyp0)}")
    print(f"   全部 delta_p=0 且非万有: {len(set(allp0)-set(univ))}；万有而某个 delta_p>0: {sum(1 for S in univ if any(v>0 for v in sing_count[S][1].values()))}")
    if len(primes) == 1:
        p = primes[0]; g = defaultdict(list)
        for S, (c, dd) in sing_count.items(): g[dd[p]].append((c, math.comb(M, len(S))))
        print("   按 delta_p(S) 分组： delta: 集合数, 奇异 R 的比例（平均）, 最小比例")
        for dl in sorted(g):
            fr = [c / t for c, t in g[dl]]
            print(f"     {dl}: {len(fr)}, {sum(fr)/len(fr):.4f}, {min(fr):.4f}")
        both = sum(v for (x, y), v in zero_pairs_delta.items() if x > 0 and y > 0)
        print(f"   零子式中 delta(R)>0 且 delta(S)>0 的 {both}/{total_zero}")
    sys.stdout.flush()

if __name__ == "__main__":
    for M in [int(x) for x in sys.argv[1:]] or [4, 5, 6, 7, 8, 9, 10, 12]:
        run(M)
