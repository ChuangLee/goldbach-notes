"""T16 草稿。固定范围的整数检验。运行本文件生成同目录的 results.json。"""

from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import json

import numpy as np


def sieve(limit):
    flag = bytearray(b"\x01") * (limit + 1)
    flag[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if flag[p]:
            start = p * p
            flag[start::p] = bytes((limit - start) // p + 1)
    return flag


def two_class_runs():
    # 2、3 只留一条模 6 进展。其上其余素模的禁类可由 CRT 独立平移。
    rows = []
    for z in (2, 3, 5, 7, 8, 11, 13, 16):
        if z == 2:
            rows.append(dict(z=z, run=1))
            continue
        period = prod(p for p in (5, 7, 11, 13) if p <= z)
        unit = np.gcd(np.arange(period), period) == 1
        best_gap, witness = 0, None
        for delta in np.flatnonzero(unit):
            survivors = np.flatnonzero(unit & np.roll(unit, delta))
            gaps = np.diff(np.append(survivors, survivors[0] + period))
            i = int(gaps.argmax())
            if gaps[i] > best_gap:
                best_gap = int(gaps[i])
                witness = (int(delta), int(survivors[i]))
        delta, start = witness
        assert all(gcd(j, period) > 1 or gcd(j-delta, period) > 1
                   for j in range(start+1, start+best_gap))
        assert all(gcd(j, period) == gcd(j-delta, period) == 1
                   for j in (start, start+best_gap))
        rows.append(dict(z=z, period=period, deltas=int(unit.sum()),
                         delta=delta, start=start, step_gap=best_gap, run=6*best_gap-1))
    # 小范围再走原空间，枚举包括重复禁类的所有偶差与所有循环起点。
    for row in rows:
        z = row["z"]
        if z > 8:
            continue
        period = prod(p for p in (2, 3, 5, 7) if p <= z)
        worst = 0
        for h in range(0, period, 2):
            ok = [a for a in range(period) if gcd(a*(a-h), period) == 1]
            worst = max(worst, max(b-a-1 for a, b in zip(ok, ok[1:]+[period+ok[0]])))
        assert worst == row["run"]
    return rows


def bound_at_32(length=170):
    # 2、3 留下模 6 一列。固定该列上 5、7、11 的选择后，
    # 各后续素模最多击中两个最大剩余类。用整数位掩码计数。
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    masks = {p: [sum(1 << j for j in range(a, length, p)) for a in range(p)]
             for p in primes}
    pairs = {p: [a | b for a, b in combinations(masks[p], 2)] for p in primes[:3]}
    full = (1 << length)-1
    smallest = length
    checked = 0
    for m5 in pairs[5]:
        for m7 in pairs[7]:
            for m11 in pairs[11]:
                remaining = full & ~(m5 | m7 | m11)
                capacity = 0
                for p in primes[3:]:
                    sizes = sorted((remaining & mask).bit_count() for mask in masks[p])
                    capacity += sizes[-1] + sizes[-2]
                smallest = min(smallest, remaining.bit_count()-capacity)
                checked += 1
    assert checked == 11550 and smallest > 0
    return dict(column_length=length, fixed_choices=checked, min_surplus=smallest,
                run_upper=6*length-1)


def gap_templates(flag):
    # floor(q^(2/3))，随后用整数调整浮点初值。
    def reach(q):
        bound = int(q**(2/3))
        while (bound+1)**3 <= q*q:
            bound += 1
        while bound**3 > q*q:
            bound -= 1
        return bound

    primes = [p for p in range(2, 200_201) if flag[p]]
    summary = dict(tested=0, failed=[], max_shifts=0, example=None, last_q=0)
    for i, (q, following) in enumerate(zip(primes, primes[1:])):
        if q < 101 or q > 200_000:
            continue
        gap = following-q
        offsets = list(range(1, gap, 2))
        remaining = set(offsets)
        chosen = []
        available = []
        bound = reach(q)
        for j in range(i, -1, -1):
            d = q-primes[j]
            if d > bound:
                break
            if d % 2 == 0:
                available.append(d)
        # 只遍历每个偏移一次来建立掩码，贪心平手取较小的 d。
        masks = [(d, {t for t in offsets if flag[t+d]}) for d in available]
        while remaining:
            d, hits = max(masks, key=lambda pair: len(pair[1] & remaining))
            if not (hits & remaining):
                break
            chosen.append(d)
            remaining.difference_update(hits)
        cap = 2*(2*gap-1).bit_length()
        if remaining or len(chosen) > cap:
            summary["failed"].append(dict(q=q, g=gap, missing=sorted(remaining), shifts=chosen))
        else:
            assert all(flag[q-d] for d in chosen)
            assert all(any(flag[t+d] for d in chosen) for t in offsets)
        summary["tested"] += 1
        summary["last_q"] = q
        if len(chosen) > summary["max_shifts"]:
            summary["max_shifts"] = len(chosen)
            summary["example"] = dict(q=q, g=gap, H=bound, shifts=chosen)
    return summary


def abstract_templates(flag):
    rows = []
    for g in range(2, 257, 2):
        cap = 2*(2*g-1).bit_length()
        small = [ell for ell in range(2, cap+3) if flag[ell]]
        # 取一个共同可用的 q 模各小素数，提前保证整个形状可接受。
        c = 1
        while any(c*(c+g) % ell == 0 for ell in small):
            c += 2
        left = set(range(1, g, 2))
        chosen = []
        # 逐步扩大搜索窗，首次成功的窗立即给出直径证书。
        limit = min(2*g, g*g)
        while left:
            shifts = [d for d in range(0, limit+1, 2)
                      if all((c-d) % ell for ell in small)]
            best = max(shifts, key=lambda d: sum(flag[t+d] for t in left))
            hits = {t for t in left if flag[t+best]}
            if not hits:
                if limit == g*g:
                    break
                limit = min(2*limit, g*g)
                continue
            left -= hits
            chosen.append(best)
        shape = {0, g, *(-d for d in chosen)}
        admissible = all(len({v % ell for v in shape}) < ell
                         for ell in range(2, len(shape)+1) if flag[ell])
        success = not left and len(chosen) <= cap and admissible
        if success:
            assert max(chosen) <= g*g and all(any(flag[t+d] for d in chosen)
                                              for t in range(1, g, 2))
        rows.append(dict(g=g, shifts=chosen, success=success, missing=sorted(left)))
    return rows


def descendants(flag):
    top = 8192
    digits = tuple(range(-15, 16, 2))
    primes = [p for p in range(2, top+1) if flag[p]]
    child_digits = {p: [a for a in digits if 16*p+a >= 2 and flag[16*p+a]] for p in primes}

    def true_pair(m, floor=2):
        for p in range(max(floor, 2), m//2+1):
            if flag[p] and flag[m-p]:
                return (p, m-p)
        return None

    hist = {}
    weak_hist = {}
    true_orphans = []
    worst = dict(n=None, orphans=-1)
    for n in range(4, top+1, 2):
        decoded = set()
        for p in primes:
            if len(decoded) == 8 or p > n//2:
                break
            q = n-p
            if flag[q]:
                decoded.update(a+b for a in child_digits[p] for b in child_digits[q]
                               if 0 <= a+b < 16)
        good = {d for d in range(0, 16, 2) if true_pair(16*n+d) is not None}
        assert decoded <= good
        if n <= 256:
            # 反向逐个列举真实子对，检查父商，和正向位移表独立核对。
            reverse = set()
            for d in good:
                m = 16*n+d
                for left in range(2, m//2+1):
                    if not (flag[left] and flag[m-left]):
                        continue
                    for a in digits:
                        b = d-a
                        if b not in digits or (left-a) % 16:
                            continue
                        u, v = (left-a)//16, (m-left-b)//16
                        if min(u, v) >= 2 and flag[u] and flag[v]:
                            reverse.add(d)
                            break
                    if d in reverse:
                        break
            assert decoded == reverse
        orphans = sorted(good - decoded)
        count = len(orphans)
        hist[count] = hist.get(count, 0)+1
        # 只有真还原失败的列才需重查。一个父商可为两素数的积。
        weak_orphans = set(orphans)
        if weak_orphans:
            for u in primes:
                v = n-u
                if v < 4 or not weak_orphans:
                    break
                if not any(v % r == 0 and flag[v//r] for r in range(2, isqrt(v)+1)
                           if flag[r]):
                    continue
                v_digits = [b for b in digits if flag[16*v+b]]
                weak_orphans.difference_update(a+b for a in child_digits[u] for b in v_digits)
            true_orphans.append(dict(n=n, digits=orphans, weak_digits=sorted(weak_orphans)))
        weak_count = len(weak_orphans)
        weak_hist[weak_count] = weak_hist.get(weak_count, 0)+1
        if count > worst["orphans"]:
            worst = dict(n=n, orphans=count, digits=orphans)
    # 同一删端支撑，所有 <=n 的父对子都被破坏；八个子对子两端均 >n。
    n = 98
    deleted = {p for p in primes if p <= n//2 and flag[n-p]}
    assert all(not (flag[p] and flag[n-p]) or p in deleted for p in range(2, n//2+1))
    witnesses = {d: true_pair(16*n+d, floor=n+1) for d in range(0, 16, 2)}
    assert all(pair and not (set(pair) & deleted) for pair in witnesses.values())
    return dict(range=[4, top], histogram=hist, weak_histogram=weak_hist,
                true_orphans=true_orphans, worst=worst,
                deletion=dict(n=n, removed=sorted(deleted), child_witnesses=witnesses))


def cover_checks(flag):
    rows = []
    for n in range(4, 4001, 2):
        z = isqrt(n)
        cols = [ell for ell in range(2, z+1) if flag[ell] and n % ell]
        pool = [p for p in range(2, n//2+1) if flag[p] and n % p]
        missed = [p for p in pool if all((n-p) % ell for ell in cols)]
        assert missed == [p for p in pool if flag[n-p]]
        literal = [p for p in range(2, n//2+1) if flag[p] and flag[n-p]]
        assert len(literal) == len(missed) + int(bool(flag[n//2]))
        if n in (98, 1000, 4000):
            unit_pool = [p for p in pool if p > z]
            period = 1
            single_at = None
            late_hits = 0
            for ell in cols:
                if period > n//2 and single_at is None:
                    single_at = ell
                if single_at is not None:
                    assert len({p % period for p in unit_pool}) == len(unit_pool)
                    late_hits += sum((n-p) % ell == 0 for p in unit_pool)
                period *= ell
            rows.append(dict(n=n, z=z, medium_primes=len(unit_pool), missed=len(missed),
                             medium_missed=sum(p > z for p in missed),
                             first_certain_singleton_stage=single_at, late_hits=late_hits))
    return dict(even_targets=1999, fibres=rows)


def main():
    flag = sieve(210_000)
    outputs = dict(status="草稿，有限计算，未经独立审稿",
                   two_class_runs=two_class_runs(), bound_at_32=bound_at_32(), coverage=cover_checks(flag),
                   descendants=descendants(flag), abstract_templates=abstract_templates(flag),
                   gap_templates=gap_templates(flag))
    Path(__file__).with_name("results.json").write_text(
        json.dumps(outputs, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
