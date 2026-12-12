"""样本外预言，写在生成、读取本次两组卷积数据之前。

偶数 N；z(M)=C(M)/sqrt(M)；先放 z(kN)，对 z(N) 取共轭。
两个半开窗 [160000,320000)、[320000,640000)，整窗去均值。
k = 2,3,4,5,6,7,9,15；主表用第二窗，第一窗同时公布。
lambda*chi7：取 3 为原根，chi7(3)=exp(i*pi/3)，阶为 6。
预言 chi7(k)^2/sqrt(k)，7|k 时为零。上述 k 的辐角依次是
-120,+120,+120,-120,0,无,-120,0 度。
mu*chi4：偶 k 或非平方自由 k 为零；其余为
prod_{p|k} (p-1)/((p+1)*sqrt(p*(1-2/p^2+1/p^3)))。
k=3 按 3∤N、3||N、9|N 分层，另预测 0.2474、0.4629、0.4330。
这些是固定特征乘 Rademacher 模型对确定性序列的外推。

只经 tools/run-limited.sh -m 3 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 experiments/T34-diagonal-law/check.py 运行（以上两行组成一个命令）。
X=9600000。int8 筛表各 9.6 MB。按奇偶拆分，每次仅做一个 960 万点 FFT；
一个 complex128 FFT 数组 153.6 MB，累加表 76.8 MB，加工作区估计 <1.2 GiB。
"""

import math
import resource

import numpy as np
from scipy import fft


X = 9_600_000
HALF = X // 2
SCALES = (2, 3, 4, 5, 6, 7, 9, 15)
WINDOWS = ((160_000, 320_000), (320_000, 640_000))
CHI7 = np.zeros(7, dtype=np.complex128)
for exponent in range(6):
    CHI7[pow(3, exponent, 7)] = np.exp(1j * math.pi * exponent / 3)
CHI4 = np.array([0, 1, 0, -1], dtype=np.int8)


def pred_mu(k):
    if k % 2 == 0:
        return 0.0
    result = 1.0
    for p in range(3, k + 1, 2):
        if k % p == 0:
            k //= p
            if k % p == 0:
                return 0.0
            result *= (p - 1) / ((p + 1) * math.sqrt(p * (1 - 2 / p**2 + 1 / p**3)))
    return result


def pred_stratum(n):
    def density(m):
        return 1 - (1 if m % 9 == 0 else 2) / 9

    return (1 - (1 if n % 3 == 0 else 2) / 3) / math.sqrt(3 * density(n) * density(3 * n))


def sieve():
    prime = np.ones(X, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(X - 1) + 1):
        if prime[p]:
            prime[p * p :: p] = False
    lam = np.ones(X, dtype=np.int8)
    lam[0] = 0
    squarefree = np.ones(X, dtype=bool)
    squarefree[0] = False
    for item in np.flatnonzero(prime):
        p = int(item)
        power = p
        while power < X:
            lam[power::power] *= -1
            power *= p
        if p * p < X:
            squarefree[p * p :: p * p] = False
    return lam, squarefree


def complex_even_convolution(lam):
    result = np.zeros(HALF + 1, dtype=np.complex128)
    for parity in (0, 1):
        buf = np.zeros(X, dtype=np.complex128)
        for j in range(7):
            first = 2 * j + parity
            buf[j:HALF:7] = lam[first::14] * CHI7[first % 7]
        freq = fft.fft(buf, overwrite_x=True, workers=1)
        freq *= freq
        conv = fft.ifft(freq, overwrite_x=True, workers=1)
        result[parity:] += conv[: HALF + 1 - parity]
        del conv, freq, buf
    return result


def mu_even_convolution(lam, squarefree):
    buf = np.zeros(X, dtype=np.float64)
    buf[:HALF] = lam[1::2] * squarefree[1::2]
    buf[1:HALF:2] *= -1
    freq = fft.rfft(buf, overwrite_x=True, workers=1)
    del buf
    freq *= freq
    conv = fft.irfft(freq, n=X, overwrite_x=True, workers=1)
    result = np.zeros(HALF + 1, dtype=np.float64)
    result[1:] = np.rint(conv[:HALF])
    return result


def check_small(result, values):
    for m in (2, 4, 6, 10, 42, 128, 510):
        expected = np.dot(values[1:m], values[m-1:0:-1])
        np.testing.assert_allclose(result[m // 2], expected, atol=1e-7, rtol=0)


def moments(x, y):
    cross = (x * y.conj()).sum()
    norm_x = np.vdot(x, x).real
    norm_y = np.vdot(y, y).real
    return np.array([x.size, x.sum(), y.sum(), cross, norm_x, norm_y], dtype=np.complex128)


def correlation(stats, center):
    count, sx, sy, cross, vx, vy = stats
    if center:
        cross -= sx * sy.conj() / count
        vx -= abs(sx) ** 2 / count
        vy -= abs(sy) ** 2 / count
    return cross / math.sqrt(vx.real * vy.real)


def measure(conv, ns, k, label):
    x = conv[k * ns // 2] / np.sqrt(k * ns)
    y = conv[ns // 2] / np.sqrt(ns)
    blocks = np.array([moments(xb, yb) for xb, yb in zip(np.array_split(x, 20), np.array_split(y, 20))])
    total = blocks.sum(axis=0)
    rho = correlation(total, True)
    raw = correlation(total, False)
    leave_out = np.array([correlation(total - block, True) for block in blocks])
    se = math.sqrt(len(blocks) - 1) * np.std([leave_out.real, leave_out.imag], axis=1)
    print(f"{label:13} {k:2}  {rho.real:+.5f} {rho.imag:+.5f}  "
          f"{se[0]:.5f} {se[1]:.5f}  {abs(raw-rho):.6f}")


def report(world, conv):
    for lo, hi in WINDOWS:
        ns = np.arange(lo, hi, 2, dtype=np.int64)
        print(f"{world}  [{lo},{hi})  n={ns.size}", flush=True)
        print("sample         k  corr.Re  corr.Im   se.Re   se.Im   |raw-centered|")
        for k in SCALES:
            measure(conv, ns, k, "even")
        if world == "mu*chi4":
            for label, mask in (("3 !| N", ns % 3 != 0),
                                ("3 || N", (ns % 3 == 0) & (ns % 9 != 0)),
                                ("9 | N", ns % 9 == 0)):
                measure(conv, ns[mask], 3, label)


def main():
    print("Predictions  k  lambda*chi7.Re  lambda*chi7.Im  mu*chi4")
    for k in SCALES:
        pred = CHI7[k % 7] ** 2 / math.sqrt(k)
        print(f"{k:14}   {pred.real:+.5f}        {pred.imag:+.5f}     {pred_mu(k):+.5f}")
    print("mu*chi4 k=3 strata:", *(f"{pred_stratum(n):.5f}" for n in (2, 6, 18)), flush=True)

    lam, squarefree = sieve()
    small = np.arange(511)
    conv = complex_even_convolution(lam)
    check_small(conv, lam[small] * CHI7[small % 7])
    report("lambda*chi7", conv)
    del conv
    conv = mu_even_convolution(lam, squarefree)
    check_small(conv, (lam[small] * squarefree[small] * CHI4[small % 4]).astype(float))
    report("mu*chi4", conv)
    print("Direct sums OK; peak RSS (KiB):", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    main()
