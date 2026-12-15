#!/usr/bin/env python3
"""X46 独立分支。默认只用标准库。--addresses 增加 NumPy 与 3f028e2 的字表。"""
from argparse import ArgumentParser
from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import comb, prod
import json


def digits(t):
    return ''.join(map(str, t))


def mask_id(rows):
    return sum(1 << i for i in rows)


def small():
    """3^9 张标量表逐张计算，完全独立于消元与匹配。"""
    grid = list(product(range(3), repeat=2))
    L = [[prod(x**u for x, u in zip(pt, e)) % 3 for pt in grid] for e in grid]
    tests = [(digits(t), grid.index(t)) for t in [(1, 1), (1, 2), (2, 2)]]
    seen = {t: {} for t, _ in tests}
    for v in product(range(3), repeat=9):
        h = [sum(a*b for a, b in zip(r, v)) % 3 for r in L]
        k = 9 - v.count(0)
        for t, j in tests:
            if not h[j]:
                continue
            for f in combinations([i for i, a in enumerate(h) if not a], 3):
                mid = mask_id(f)
                seen[t][mid] = min(k, seen[t].get(mid, 10))
    assert all(len(table) == 56 for table in seen.values())
    return {t: dict(minima=dict(sorted(Counter(s.values()).items())),
                    ids=sorted(k for k, w in s.items() if w == 4))
            for t, s in seen.items()}


def ternary(m, reverse=False):
    """每张 W 行表只做一次消元，同时试各目标。末 m+1 列为目标向量。"""
    grid = list(product(range(3), repeat=m))
    points = grid[::-1] if reverse else grid
    n, w = len(grid), 2**m
    goals = [(1,)*(m-i)+(2,)*i for i in range(m+1)]
    check = {e: 1 << (n+j) for j, e in enumerate(goals)}
    # 每行用两个位集表示 ±1 的位置。位集加法逐位按三元域真值表。
    table = []
    for a in grid:
        v = [prod(x**i for x, i in zip(pt, a)) % 3 for pt in points]
        table.append((mask_id(j for j, x in enumerate(v) if x == 1) | check.get(a, 0),
                      mask_id(j for j, x in enumerate(v) if x == 2)))
    addr = (1 << n) - 1
    outputs = {digits(e): [] for e in goals}
    goals_mask = sum(check.values())
    visited = 0

    def finish(basis, chosen):
        nonlocal visited
        visited += 1
        yes = goals_mask
        for _, u, v in basis:
            yes &= u | v
            if not yes:
                return
        for h, (_, u, v) in enumerate(basis):
            occupied = (u | v) & addr
            matched = False
            for k, (_, a, b) in enumerate(basis):
                if h == k or not occupied & (a | b):
                    continue
                if matched:
                    return
                matched = True
                if k < h:
                    continue
                # 分量按目标归一后，两行共用的每列都须异号。
                if (u & a | v & b) & addr:
                    yes &= u & b | v & a
                if (u & b | v & a) & addr:
                    yes &= u & a | v & b
                if not yes:
                    return
        for g in goals:
            if yes & check[g]:
                outputs[digits(g)].append(chosen ^ (1 << grid.index(g)))

    def walk(basis, chosen, start, d):
        if not d:
            finish(basis, chosen)
            return
        for i in range(start, n-d+1):
            u, v = table[i]
            for p, a, b in basis:
                if u & p:
                    a, b = b, a
                elif not v & p:
                    continue
                u, v = (u & ~(a|b) | a & ~(u|v) | v & b,
                        v & ~(a|b) | b & ~(u|v) | u & a)
            k = (u | v) & addr
            assert k
            k &= -k
            if v & k:
                u, v = v, u
            new = []
            for p, a, b in basis:
                if a & k:
                    c, e = v, u
                elif b & k:
                    c, e = u, v
                else:
                    new.append((p, a, b))
                    continue
                new.append((p, a & ~(c|e) | c & ~(a|b) | b & e,
                            b & ~(c|e) | e & ~(a|b) | a & c))
            new.append((k, u, v))
            walk(new, chosen | (1 << i), i+1, d-1)

    walk([], 0, 0, w)
    assert visited == comb(n, w)
    return dict(per_target=comb(n-1, w-1), joint=visited,
                counts={t: len(v) for t, v in outputs.items()},
                ids={t: sorted(v) for t, v in outputs.items()})


def field(q):
    """u+p*v 表示 u+vX，F4 的 X²=1+X，F9 的 X²=2。"""
    if q == 4:
        p, r, s = 2, 1, 1
    elif q == 9:
        p, r, s = 3, 2, 0
    else:
        assert q in (3, 5, 7)
        p, r, s = q, 0, 0
    plus, times = [], []
    for i in range(q):
        a, b = i % p, i // p
        plus.append([((a+j) % p) + p*((b+j//p) % p) for j in range(q)])

        def mult(j):
            c, d = j % p, j // p
            return (a*c+r*b*d) % p + p*((a*d+b*c+s*b*d) % p)
        times.append([mult(j) for j in range(q)])
    inv = [0] + [row.index(1) for row in times[1:]]
    neg = [row.index(0) for row in plus]
    return plus, times, inv, neg


def direct(q, m, targets):
    """任取一组基。完整计入目标重复的表，也保留所有坐标零点。"""
    plus, times, inv, neg = field(q)
    w = (q-1)**m
    dom = list(product(range(q), repeat=m))

    def power(x, i):
        z = 1
        for _ in range(i):
            z = times[z][x]
        return z

    def monomial(x, e):
        return reduce(lambda a, b: times[a][b],
                      (power(i, j) for i, j in zip(x, e)), 1)

    def shorter(extra):
        # 等比例地址合并成一份标量，代价每个非零系数一项。
        for vals in product(range(q), repeat=len(extra)):
            v = [0] * w
            for a, b in zip(vals, extra):
                v = [plus[x][times[a][y]] for x, y in zip(v, b)]
            if v.count(1) > sum(bool(z) for z in vals):
                return True
        return False

    A = [[monomial(x, e) for x in dom] + [int(e == t) for t in targets] for e in dom]
    result = {digits(t): dict(one=0, ids=[]) for t in targets}
    for mask in combinations(range(len(dom)), w):
        hit = [j for j, t in enumerate(targets) if dom.index(t) in mask]
        if not hit:
            continue
        R = [A[k] for k in mask]
        piv = 0
        for j in range(len(dom)):
            p = next((k for k in range(piv, w) if R[k][j]), None)
            if p is None:
                continue
            R[piv], R[p] = R[p], R[piv]
            scale = times[inv[R[piv][j]]]
            T = R[piv] = [scale[v] for v in R[piv]]
            for k, row in enumerate(R):
                if k != piv and row[j]:
                    f = times[neg[row[j]]]
                    R[k] = [plus[u][f[v]] for u, v in zip(row, T)]
            piv += 1
            if piv == w:
                break
        assert piv == w
        for h in hit:
            goal = targets[h]
            response = [row[len(dom)+h] for row in R]
            if not all(response):
                continue
            extra = set()
            for v in list(zip(*R))[:len(dom)]:
                if sum(bool(a) for a in v) < 2:
                    continue
                y = tuple(times[inv[b]][a] for a, b in zip(v, response))
                nz = [a for a in y if a]
                if len(nz) != len(set(nz)):
                    break
                extra.add(tuple(times[inv[nz[0]]][a] for a in y))
            else:
                out = result[digits(goal)]
                out['one'] += 1
                disjoint = all(sum(bool(v[i]) for v in extra) <= 1 for i in range(w))
                if not disjoint:
                    if shorter(extra):
                        continue
                    raise AssertionError(('标量通过，矩阵尚须另验', q, goal, mask))
                out['ids'].append(mask_id(i for i in mask if dom[i] != goal))
    for data in result.values():
        data['ids'].sort()
        data['both'] = len(data['ids'])
    return dict(per_target=comb(len(dom)-1, w-1), result=result)


def interior(q, target):
    """素域内部指数。按乘法特征去重，再用单个含零坐标的地址构造反例。"""
    m = len(target)
    assert q in (3, 5, 7) and all(0 < a < q-1 for a in target)
    dom = list(product(range(q), repeat=m))
    cube = list(product(range(1, q), repeat=m))
    walls = [x for x in product((0, 1), repeat=m) if 0 in x]
    w, reps = len(cube), {}
    for a in dom:
        if a == target:
            continue
        reps.setdefault(tuple(i % (q-1) for i in a), []).append(a)
    assert len(reps) == w-1
    # 对每个墙点，给它一个系数，再用乘法字符表逆解其余 w 项。
    # 变化量除以原非零系数后有两个相同的非零值，就可抹掉至少两项。
    ratios = {a: [prod(pow(x, t-u, q) for x, t, u in zip(pt, target, a)) % q
                  for pt in cube] for a in dom}
    passing = []
    complete = 0
    for test in product(*reps.values()):
        complete += 1
        for pt in walls:
            active = [ratios[a] for a in test if all(x or not u for x, u in zip(pt, a))]
            if active:
                nz = [s for col in zip(*active) if (s := sum(col) % q)]
                if len(nz) > len(set(nz)):
                    break
        else:
            passing.append(mask_id(dom.index(a) for a in test))
    return dict(all=comb(len(dom)-1, w-1), complete=complete,
                survived=len(passing), ids=sorted(passing))


def addresses():
    """重建 X44 的七列，匹配原 SHA-256。整数计数从同一张表重编。"""
    import subprocess
    from pathlib import Path
    import hashlib
    import numpy as np
    from math import isqrt

    def labels(b):
        B, meta = b['B'], b['setup']
        top, z = 3*B//4, meta['z']
        vs = [int(s, 16) for s in meta['vectors_hex']]
        def primes(lo, hi, limit):
            result = []
            for p in range(lo, hi+1):
                if all(p % d for d in range(2, isqrt(p)+1)):
                    result.append(p)
                    if len(result) == limit:
                        break
            return np.array(result)
        mods = primes(B+1, 2*B, meta['m'])
        near = primes(z+1, meta['U'], meta['K'])
        R = np.ones(top, dtype=bool)
        R[:B//8+1] = False
        for j in range(2, z+1):
            R[::j] = False
        raw = np.flatnonzero(R)
        queries = np.r_[near, raw]
        data = np.zeros(len(queries), dtype=np.uint8)
        for j, p in enumerate(mods):
            mask = sum(((v >> j) & 1) << i for i, v in enumerate(vs))
            if not mask:
                continue
            ns = np.full(p, mask, dtype=np.uint8)
            a = np.arange(1, (p+1)//2, dtype=np.int64)
            ns[(a*a) % p] = 0
            data ^= ns[queries]
        assert len(set(data[:len(near)])) == 1
        x = np.zeros(B, dtype=np.uint8)
        x[raw] = data[len(near):]
        assert hashlib.sha256(x.tobytes()).hexdigest() == meta['words_sha256']
        return x

    def rank(a):
        piv = {}
        for row in a:
            v = sum(int(x & 1) << j for j, x in enumerate(row))
            while v:
                k = v.bit_length()
                if k not in piv:
                    piv[k] = v
                    break
                v ^= piv[k]
        return len(piv)

    def calc(x, n, k):
        i = np.arange(n//2, dtype=np.int64)
        a, b = 2*i+1, n-(2*i+1)
        use = ((x[a] & ((1 << k)-1)) > 0) & ((x[b] & ((1 << k)-1)) > 0)
        i, a, b = i[use], a[use], b[use]
        u = (x[a, None] >> np.arange(k)) & 1
        v = (x[b, None] >> np.arange(k)) & 1
        counts = u.T @ v

        def profile(u, v):
            hs = [(u[(i & h) == h].T @ v[(i & h) == h]) % 2 for h in range(4)]
            rs = [rank(t) for t in hs]
            first = next(j for j, z in enumerate(rs) if z)
            split = sum(rank(u[i % 2 == s].T @ v[i % 2 == s]) for s in [0, 1])
            return dict(d=first, rank=rs, lower=rs[first]*(2**first.bit_count()),
                        split=split, rows=[sum(int(x) << j for j, x in enumerate(r))
                                          for r in hs[first]])
        turns = np.flatnonzero(a < b)
        assert all(a[::-1] == b)
        swap = turns.copy()
        np.random.default_rng(n).shuffle(swap)
        idx = np.arange(len(a))
        idx[turns] = swap
        idx[len(a)-1-turns] = len(a)-1-swap
        assert np.array_equal(u[idx].T @ v[idx], counts)
        return dict(N=n, k=k, actual=profile(u, v), moved=profile(u[idx], v[idx]),
                    integer12=int(counts[0, 1]), visible=len(i))

    rel = 'experiments/X44/results.json'
    root = Path(__file__).resolve().parents[3]
    path = root / rel
    expected = '885388366a559edf3ff6f0e585bd3146d73f3103a0e1bd13e352c4cd75034733'
    raw = path.read_bytes() if path.exists() else b''
    if hashlib.sha256(raw).hexdigest() != expected:
        raw = subprocess.check_output(['git', 'show', '3f028e2:' + rel], cwd=root)
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError('unexpected X44 baseline')
    bands = json.loads(raw)['bands']
    cases = {8192: (4098, 4), 2**15: (17608, 6), 2**16: (62202, 6),
             2**17: (122662, 6), 2**20: (536232, 7)}
    return [calc(labels(row), *cases[row['B']]) for row in bands if row['B'] in cases]


def run():
    ap = ArgumentParser()
    ap.add_argument('--addresses', action='store_true', help='附加 X41/X44 复测')
    ap.add_argument('--reverse', action='store_true', help='三元消元逆序选基并逐项比对')
    opt = ap.parse_args()
    data = {'fields': 'F3,F4,F5,F7,F9', 'id': 'bit at lexicographic exponent, target excluded'}
    data['small'] = small()
    data['F3'] = tern = {str(m): ternary(m) for m in [1, 2, 3]}
    for t, row in data['small'].items():
        assert row['ids'] == tern['2']['ids'][t]
    if opt.reverse:
        for m in (1, 2, 3):
            assert ternary(m, True) == tern[str(m)]
    data['direct'] = {'4': direct(4, 2, [(1, 1), (2, 2), (1, 3), (3, 3)]),
                      '9': direct(9, 1, [(j,) for j in range(1, 9)])}
    data['interior'] = {}
    for q, goals in [(3, [(1,), (1, 1), (1, 1, 1)]),
                     (5, [(1, 1), (1, 2), (2, 2)]),
                     (7, [(1, 1), (1, 2), (2, 2), (2, 3), (1, 5)])]:
        results = {digits(t): interior(q, t) for t in goals}
        data['interior'][str(q)] = results
        if q == 3:
            for t, row in results.items():
                assert row['ids'] == tern[str(len(t))]['ids'][t]
    if opt.addresses:
        data['addresses'] = addresses()
    print(json.dumps(data, ensure_ascii=False, sort_keys=True, separators=(',', ':')))


if __name__ == '__main__':
    assert __debug__
    run()
