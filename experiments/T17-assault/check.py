"""Reproduce the exact finite checks and print RESULTS.md."""

from array import array
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import fsum, gcd, isqrt, log, prod


def prime_table(limit):
    smallest = array("I", range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if smallest[p] == p:
            for v in range(p * p, limit + 1, p):
                if smallest[v] == v:
                    smallest[v] = p
    primes = [p for p in range(2, limit + 1) if smallest[p] == p]
    return smallest, primes


def factor_cutoff(n):
    low, high = 0, n
    cube = n**3
    while high - low > 1:
        mid = (low + high) // 2
        if mid**5 <= cube:
            low = mid
        else:
            high = mid
    return low


def check(n, b, smallest, primes, rough_cut=1):
    assert n % 2 == 0 and gcd(n, b) == 1 and n > 6 * b
    first = (n + 3 * b - 1) // (3 * b)
    stop = (n + 2 * b - 1) // (2 * b)
    vmax = 2 * n // 3
    cut = factor_cutoff(n)
    assert 1 <= rough_cut <= cut
    factors, paired = Counter(), Counter()
    for r in primes[bisect_left(primes, first):bisect_left(primes, stop)]:
        if n % r == 0:
            continue
        v = n - b * r
        if smallest[v] <= rough_cut:
            continue
        if smallest[v] == v:
            paired[v] += b
        while v > 1:
            q = smallest[v]
            factors[q] += b
            v //= q

    # Read each short prime-power column directly as a residue class of r.
    columns = Counter()
    for ell in primes[:bisect_right(primes, cut)]:
        if ell <= rough_cut or n * b % ell == 0:
            continue
        modulus = ell
        while modulus <= vmax:
            a = n * pow(b, -1, modulus) % modulus
            for r in range(first + (a - first) % modulus, stop, modulus):
                if smallest[r] == r and n % r != 0 and smallest[n - b * r] > rough_cut:
                    columns[ell] += b
            modulus *= ell
    expected_short = Counter({q: e for q, e in factors.items() if q <= cut})
    assert columns == expected_short, (n, b, "prime-power columns")

    # The other enumeration visits only proper cofactors. It never tests m = 1.
    proper = Counter()
    for q in primes[bisect_right(primes, cut):bisect_right(primes, 2 * n // 9)]:
        lower = max(3, (n // 2) // q + 1)
        if lower % 2 == 0:
            lower += 1
        for m in range(lower, vmax // q + 1, 2):
            if smallest[m] <= rough_cut:
                continue
            br = n - m * q
            if br % b == 0:
                r = br // b
                if smallest[r] == r and n % r != 0:
                    proper[q] += b
    large = factors - columns
    terminal = Counter({q: e for q, e in factors.items() if 9 * q > 2 * n})
    assert large == proper + paired and terminal == paired, (n, b, "cofactors")
    return large, proper, paired


def log_mass(counts):
    return fsum(exponent * log(q) for q, exponent in counts.items())


def check_denominators(smallest):
    # Test the rational intermediate bound used before log(R/e) in (15).
    radii = (5, 11, 17, 31, 64, 127)
    harmonic = [Fraction(0)]
    for k in range(1, max(radii) + 1):
        harmonic.append(harmonic[-1] + Fraction(1, k))
    cases = 0
    for radius in radii:
        eligible = [q for q in (3, 5, 7, 11) if q <= radius]
        for size in range(len(eligible) + 1):
            for extra in combinations(eligible, size):
                denominator = Fraction(0)
                for d in range(1, radius + 1):
                    term = Fraction(1)
                    n = d
                    while n > 1:
                        q = smallest[n]
                        n //= q
                        if n % q == 0:
                            term = 0
                            break
                        rho = 1 + (q in extra)
                        term *= Fraction(rho, q - rho)
                    denominator += term
                lower = Fraction(0)
                for count in range(len(extra) + 1):
                    for subset in combinations(extra, count):
                        e = prod(subset)
                        if e <= radius:
                            lower += harmonic[radius // e] / prod(q - 2 for q in subset)
                assert denominator >= lower, (radius, extra)
                cases += 1
    return cases


def main():
    selected = (86, 10000, 100000, 510510, 1000000, 1048576, 2000000)
    smallest, primes = prime_table(max(selected))
    denominator_cases = check_denominators(smallest)
    empty_with_large = []
    for n in range(8, 4097, 2):
        large, _, paired = check(n, 1, smallest, primes)
        if large and not paired:
            empty_with_large.append(n)
        _, _, rough_paired = check(n, 1, smallest, primes, min(7, factor_cutoff(n)))
        assert paired == rough_paired, (n, "prime complements survive")

    fake_tests = 0
    for n in selected[1:]:
        # A prime b growing with the sample scale and not dividing n.
        index = bisect_left(primes, int(log(n) ** 2) + 1)
        while n % primes[index] == 0:
            index += 1
        _, _, paired = check(n, primes[index], smallest, primes)
        _, _, rough_paired = check(n, primes[index], smallest, primes, 13)
        assert paired == rough_paired, (n, "weighted prime complements survive")
        fake_tests += 1

    print("# T17 · 补数素因子的逐项核对\n")
    print("[数值证据] 在本目录运行 `python3 check.py > RESULTS.md` 可复现。"
          "素因子截点用整数比较 `q**5 > N**3`。所有恒等式都比较整数素因子重数。"
          "表中两列比值最后才取浮点对数。\n")
    print(f"逐个检查了 8 至 4096 的 {len(range(8, 4097, 2))} 个偶数。"
          "一路分解全部补数，另一路按模素数幂枚举小因子、按奇余因子 m≥3 枚举大因子。"
          "两路相减还原的素因子表与直接枚举到的素补数完全一致。"
          "每个目标再筛至 7（小目标取其与大因子截点整数部的较小值），"
          "用补数最小素因子与余因子最小素因子两种筛法核对，所有素补数均保留。"
          f"在这段范围内，大因子质量正而 E 失败的全部目标为 {'、'.join(map(str, empty_with_large))}。"
          f"另用 {fake_tests} 个首端支撑为 b 乘素数的样本核对了同一组恒等式。\n")
    print(f"另对 {denominator_cases} 组大筛半径与附加禁类素数集，用有理数逐项计算式 (15) 的分母，"
          "以及证明中以调和和代替对数时的较强下界，所有比较均通过。\n")
    print("| N | 未预筛的大因子质量 / (N/6) | 未预筛时合数质量占比 | 另取预筛界 z | 预筛后 m>1 个数 | 非对角无序中心素数对 |")
    print("|---:|---:|---:|---:|---:|---:|")
    for n in selected:
        large, proper, paired = check(n, 1, smallest, primes)
        z = 7 if n == 86 else 31
        _, rough_proper, rough_paired = check(n, 1, smallest, primes, z)
        assert paired == rough_paired
        total = log_mass(large)
        print(f"| {n} | {total * 6 / n:.6f} | {log_mass(proper) / total:.6f} | {z} | "
              f"{sum(rough_proper.values())} | {sum(paired.values())} |")
    print("\n86 的四个补数为 57、55、49、45。越过截点的只有 57 的素因子 19，"
          "其余因子为 3。43+43 是对角表示。表内的有限预筛界只用于检验恒等式。")


if __name__ == "__main__":
    main()
