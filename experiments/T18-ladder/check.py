"""Reproduce the T18 tables with integer arithmetic and the Python standard library."""

from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt, prod


PRIME_LIMIT = 100_000
CORE_LIMIT = 1_000
COLORS = range(4)
EXCEPTIONS = {
    0: (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 59, 61, 67, 101, 109, 163),
    3: (2, 3, 5, 7, 11, 17),
    2: (2, 3, 11),
}


def factor_table(limit):
    smallest = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if smallest[p] == p:
            for n in range(p * p, limit + 1, p):
                if smallest[n] == n:
                    smallest[n] = p
    omega = [0] * (limit + 1)
    for n in range(2, limit + 1):
        omega[n] = 1 + omega[n // smallest[n]]
    return smallest, omega


def trial_color(n, flipped=()):
    exponent = 0
    d = 2
    while d * d <= n:
        while n % d == 0:
            exponent += 3 if d in flipped else 1
            n //= d
        d += 1
    if n > 1:
        exponent += 3 if n in flipped else 1
    return exponent % 4


def support(total, h):
    found = set()
    for a in range(1, total // 2 + 1):
        if h[a] == h[total - a]:
            found.add(h[a])
            if len(found) == 4:
                break
    return found


def witness_one(total, h):
    return next((a for a in range(1, total // 2 + 1) if h[a] == h[total - a] == 1), None)


def missing_groups(primes, h, multiplier):
    groups = defaultdict(list)
    for p in primes:
        found = support(multiplier * p, h)
        groups[tuple(c for c in COLORS if c not in found)].append(p)
    return groups


def verify_with_bitsets(groups_by_multiplier, h):
    limit = len(h) - 1
    size = limit // 8 + 1
    forward = [bytearray(size) for _ in COLORS]
    reverse = [bytearray(size) for _ in COLORS]
    for n in range(1, limit + 1):
        c = h[n]
        forward[c][n // 8] |= 1 << (n % 8)
        reflected = limit - n
        reverse[c][reflected // 8] |= 1 << (reflected % 8)
    colors = [int.from_bytes(bits, "little") for bits in forward]
    reflections = [int.from_bytes(bits, "little") for bits in reverse]
    for d, groups in groups_by_multiplier.items():
        for missing, primes in groups.items():
            for p in primes:
                # Bit n of the shifted reflection selects the color at d*p - n.
                shift = limit - d * p
                absent = tuple(c for c in COLORS if (colors[c] & (reflections[c] >> shift)) == 0)
                assert absent == missing


def format_set(values):
    return "{" + ", ".join(map(str, values)) + "}" if values else "∅"


def model(p, flipped):
    h = [0] + [trial_color(n, flipped) for n in range(1, 2 * p)]
    for a in range(1, 2 * p):
        for b in range(1, (2 * p - 1) // a + 1):
            assert h[a * b] == (h[a] + h[b]) % 4
        assert h[a] % 2 == trial_color(a) % 2
    assert h[2] == h[3] == h[p] == 1
    assert support(2 * p, h) == {1, 2, 3}
    partners = [next(n for n in range(1, p) if h[n] == 3 and h[p - n] == c) for c in (0, 1, 2)]
    n = next(n for n in range(p // 3 + 1, p // 2 + 1) if h[3 * n - p] != (h[n] + 1) % 4)
    u, v = p - 2 * n, 3 * n - p
    return h, partners, (n, u, v), (h[n], h[u], h[v])


def cycle_assignments(allowed):
    # Colors at n, p-2n, 3n-p, p-(3n-p). All four edges have total 2p after scaling.
    for x, y, z, w in product(COLORS, repeat=4):
        edges = ((x + 2, y + 1), (y + 2, z + 2), (z + 1, w + 1), (w, x + 1))
        if all((a % 4, b % 4) in allowed for a, b in edges):
            yield x, y, z, w


def check_sharp_mask():
    opposite = {(a, (a + 2) % 4) for a in COLORS}
    free_edges = [(a, b) for a, b in combinations_with_replacement(COLORS, 2) if (a, b) not in opposite]
    valid_masks = []
    for mask in range(1 << len(free_edges)):
        allowed = opposite.copy()
        for j, (a, b) in enumerate(free_edges):
            if mask & (1 << j):
                allowed.update(((a, b), (b, a)))
        if all(y == (x + 3) % 4 and z == (x + 1) % 4 for x, y, z, w in cycle_assignments(allowed)):
            valid_masks.append(mask)
    assert valid_masks == [0]
    return 1 << len(free_edges)


def main():
    smallest, omega = factor_table(2 * PRIME_LIMIT)
    h = [v % 4 for v in omega]
    primes = [p for p in range(2, PRIME_LIMIT + 1) if smallest[p] == p]
    assert all(h[n] == trial_color(n) for n in range(1, 2 * CORE_LIMIT + 1))
    groups_by_multiplier = {d: missing_groups(primes, h, d) for d in (1, 2)}
    verify_with_bitsets(groups_by_multiplier, h)
    print("# T18 · 四色模式的有限检验\n")
    print("运行 `python3 experiments/T18-ladder/check.py` 可重现本页。Python 标准库即可。\n")
    print("最小素因子递推给出 Ω。对总和 T 扫过 1 ≤ a ≤ ⌊T/2⌋，保留 h(a) = h(T−a) 的颜色，h = Ω mod 4。集齐四色才提前停止，因此每个报告为缺失的颜色都已穷尽半区间。另对每个颜色集合与其在 T 的反射作位集求交，对所有目标逐项复核。表中的数量是素数目标数。\n")
    for d, name in ((1, "p"), (2, "2p")):
        groups = groups_by_multiplier[d]
        assert sum(map(len, groups.values())) == len(primes)
        print(f"## 总和 {name}\n")
        print(f"[数值证据] p ≤ {PRIME_LIMIT}，共 {len(primes)} 个素数，含 2、3。\n")
        print("| 缺失颜色集 | 素数个数 | 对应的 p |\n|---|---:|---|")
        for missing, ps in sorted(groups.items()):
            which = ", ".join(map(str, ps)) if missing else "表中其余全部素数"
            print(f"| {format_set(missing)} | {len(ps)} | {which} |")
        print()
    twice = groups_by_multiplier[2]
    print("## 素数基础命题及其全部有限补证\n")
    print("| 核的 Ω | 2p 上所需颜色 c | 实测缺色素数 X_c | 范围内合格素数通过数 / 应检数 |")
    print("|---:|---:|---|---:|")
    for r in (2, 3, 4):
        c = (2 - r) % 4
        missing = sorted(p for colors, ps in twice.items() if c in colors for p in ps)
        assert tuple(missing) == EXCEPTIONS[c]
        tested = len(primes) - len(missing)
        print(f"| {r} | {c} | {format_set(missing)} | {tested} / {tested} |")
    print("\n对角 p+p 给出颜色 1。三个基础命题在超过本表的素数上仍待证明。\n")
    print("| r | 全部素因子属于 X_c 的核数 | 最大 2m | 最大最小左端 a（对应 m） | Ω(m)=r、2≤m≤1000 的通过数 / 应检数 |")
    print("|---:|---:|---:|---|---:|")
    for r in (2, 3, 4):
        c = (2 - r) % 4
        cores = [prod(factors) for factors in combinations_with_replacement(EXCEPTIONS[c], r)]
        assert len(cores) == len(set(cores))
        witnesses = []
        for m in cores:
            a = witness_one(2 * m, h)
            assert a is not None and trial_color(a) == trial_color(2 * m - a) == 1
            witnesses.append((a, m))
        largest, worst_m = max(witnesses)
        small = [m for m in range(2, CORE_LIMIT + 1) if omega[m] == r]
        passed = sum(witness_one(2 * m, h) is not None for m in small)
        assert passed == len(small)
        print(f"| {r} | {len(cores)} | {2 * max(cores)} | {largest}（{worst_m}） | {passed} / {len(small)} |")
    print("\n核表含重复素因子。每个有限补证的两端又经独立试除复核。最后一列单独检查只用颜色 1 的等价约化。\n")
    print("## 反射反模型与闭链检验\n")
    print("| p | 在哪些素数把 i 换为 −i | S(p) | S(2p) | 输入色 3 在 p 的伙伴色分别为 0、1、2 时的 n | (n,u,v) | 三处颜色 |")
    print("|---:|---|---|---|---|---|---|")
    for p, flips in ((29, ()), (61, ()), (181, (11, 17, 19, 41))):
        colors, rows, points, values = model(p, flips)
        print(f"| {p} | {format_set(flips)} | {format_set(sorted(support(p, colors)))} | {format_set(sorted(support(2 * p, colors)))} | {tuple(rows)} | {points} | {values} |")
    masks = check_sharp_mask()
    print(f"\n令 u=p−2n、v=3n−p。三行均违反 h(v)=h(n)+1（模 4）。保留全部差 2 的配对后，共有 {masks} 个对称许可表。每表穷举四条边上的 4⁴ 种颜色赋值，只有恰好允许差 2 的表总能推出奇延拓的两条上区间等式。此项另有手证。")


if __name__ == "__main__":
    main()
