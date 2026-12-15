"""X49 问答复演。Python 3 标准库。在 goldbach-notes 根目录运行，可用首个参数另给仓库路径。
只读 X42、X49 的已发布数据。输出 JSON。选题用过旧数据，复演检验局部可实现性。
"""
from collections import Counter, defaultdict
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import sys

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".") / "experiments"
MODS = (13, 17, 19, 23, 29, 31)
BOUND = 211
CASES = (6, 7, 8, 9, 10)
SOURCES = {
    "X42/tables.json": "f866f478cf5c280c31a4374baeed381fa3a9df4a4ba6c3e964f5b1f380b90967",
    "X42/matching.json": "8b0d26a051b64d7733ddb3b1f9726d5622827f3fe01eb9f609c118f7b44a1009",
    "X49/shadow.json": "45475d535e9e3056b37b806b5dea4b3d3a9d07b3b9f65008a1eb12f4f93b27b5",
}


def read(name):
    data = (ROOT / name).read_bytes()
    if sha256(data).hexdigest() != SOURCES[name]:
        raise ValueError("输入与本次复演的版本不同 " + name)
    return json.loads(data)


def sieve(n, bound):
    keep = bytearray([1]) * (n + 1)
    keep[:2] = bytes(2)
    for p in range(2, min(bound, isqrt(n)) + 1):
        if keep[p]:
            keep[p*p::p] = bytes(1 + (n - p*p) // p)
    return keep


def plan(x, targets, witness, face):
    left, right = (49*x + 63)//64, 63*x//64
    assert min(targets)-right > BOUND and max(targets)-left < x//2
    assert 2*left > max(targets) and left > x//2
    rough = sieve(x, BOUND)
    pool = [y for y in range(left, right+1) if rough[y]]
    killed = {t: {y for y in pool if any((t-y) % p == 0 for p in MODS)} for t in targets}
    columns = []
    for a in face:
        holes = (targets - witness) | {a}
        z = sorted(set.intersection(*(killed[t] for t in holes)))
        cells = {s: [y for y in z if rough[s-y]] for s in sorted(targets-holes)}
        columns.append((a, sorted(holes), z, cells))
    return pool, columns


def full_pairs(table, s):
    # 无序且含相等项。s-y 在 X/2 以下，J 中的改动不可能形成上上配对。
    return sum(table[s-y] for y in range(2, s//2+1) if table[y])


def controls(x, data, targets, pool, prime, column):
    a, holes, z, cells = column
    s = min(cells)
    v = set(cells[s])
    assert (x, a, s) == (2102038, 2145990, 2291520)
    lo, hi = (49*x+63)//64, 63*x//64
    tag = {y: sum(prime[t-y] << j for j, t in enumerate(sorted(targets))) for y in pool}
    rough = sieve(x, BOUND)
    code = {y: sum(any((t-y) % p == 0 for p in MODS) << j for j,t in enumerate(holes))
            for y in pool if rough[s-y]}
    assert len(holes) == 3 and v == {y for y, c in code.items() if c == 7}
    groups = defaultdict(lambda: defaultdict(list))
    for y in sorted(code, reverse=True):
        groups[tag[y], y%3][prime[y], code[y]].append(y)

    def verify(swaps, order):
        alt = prime.copy()
        assert len({y for pair in swaps for y in pair}) == 2*len(swaps)
        for u, w in swaps:
            assert prime[u] and not prime[w] and tag[u] == tag[w] and u%3 == w%3
            assert u in code and w in code
            alt[u], alt[w] = 0, 1
        assert prime[:x//2] == alt[:x//2]
        for arr in (prime, alt):
            assert sum(arr[x//2:]) == data["b"] and sum(arr[lo:hi+1]) == data["j"]
        def base(arr):
            return Counter((tag[y],y%3) for y in pool if arr[y])
        assert base(prime) == base(alt)
        # 顺序一保留目标 s 的下端素位与余数。顺序二额外保留八目标的下端素位向量。
        def margin(arr, mask):
            return Counter((tag[y] if order == 2 else prime[s-y], y%3, code[y] & mask)
                           for y in code if arr[y])
        for mask in range(8):
            if bin(mask).count('1') <= order:
                assert margin(prime, mask) == margin(alt, mask)
        totals = {t: [full_pairs(arr,t) for arr in (prime,alt)] for t in sorted(targets)}
        assert all(l == r for l,r in totals.values())
        local = [sum(arr[y] * prime[s-y] for y in z) for arr in (prime,alt)]
        upper = [sum(arr[y] for y in v) for arr in (prime,alt)]
        lower = sum(prime[s-y] for y in v)
        assert local[0] >= upper[0]+lower-len(v) > local[1]
        return dict(order=order, unchanged_global_unordered_pairs=totals, local_pairs=local,
                    upper_counts_in_cell=upper, lower_count_in_cell=lower, positions=len(v),
                    guaranteed_real=upper[0]+lower-len(v), swaps=swaps)

    # 每块八个地址的模 3 余数、八项下端素位相同。按 111 100 010 001 / 000 011 101 110 交替。
    blocks = []
    for key, b in sorted(groups.items()):
        odd = [b[1,j] for j in (7,4,2,1)]
        even = [b[0,j] for j in (0,3,5,6)]
        for block in zip(*(odd+even)):
            assert [code[u] for u in block] == [7,4,2,1,0,3,5,6]
            blocks.append(block)
    pairwise = verify([(u,w) for block in blocks for u,w in zip(block[:4],block[4:])], 2)
    pairwise["block_count"] = len(blocks)
    pairwise["block_order"] = [7,4,2,1,0,3,5,6]
    pairwise["first_block"] = blocks[0]

    # 另作只保留单项的对照。先移空 111，再在目标下端素位和余数相同的层内各补回流失的单项。
    def sig(key):
        return (key[0] >> sorted(targets).index(s)) & 1, key[1]
    need, swaps = Counter(), []
    for key,b in sorted(groups.items()):
        for u in b[1,7]:
            dest = next(d for d in (3,5,6,1,2,4,0) if b[0,d])
            swaps.append((u, b[0,dest].pop()))
            for q in (1,2,4):
                if not dest & q:
                    need[sig(key),q] += 1
    for (sg,q), shortage in sorted(need.items()):
        for key,b in sorted(groups.items()):
            if sig(key) != sg:
                continue
            while shortage and b[1,0] and b[0,q]:
                swaps.append((b[1,0].pop(), b[0,q].pop()))
                shortage -= 1
        assert shortage == 0
    single = verify(swaps, 1)
    assert single["local_pairs"][1] == 0
    return dict(kind="真素数表分别与两份合成上端标签表比较，下端固定",
                preserved="两配额、模 3、八目标全表配对数。单项对照还固定各条件按目标下端素位和模 3 分层的计数。"
                 "双项对照固定任意两条件按八目标下端素位和模 3 分层的联合计数。",
                domain="y 在 J 且 y 和 s-y 均不含不超过 211 的素因子。位 j 表示 holes[j]-y 被 MODS 中至少一项整除。",
                s=s, a=a, J=[lo, hi], holes=holes, quota=[data["b"], data["j"]],
                single=single, pairwise=pairwise)


def run(i, data, single, old):
    x = data["x"]
    assert single["x"] == old["x"] == x
    probe = old["probe"]
    T = set(map(int, data["ports"]))
    S = set(map(int, probe["witness"]))
    A = list(map(int, probe["face"]))
    F, G = [[set(map(int, b)) for b in law["minimal"]] for law in
            [data["two"]["law"], single["law"]]]
    assert set(A) <= S <= T and S in F and any(g <= S for g in G)
    assert not any(set(A) <= g for g in G) and len(A) == probe["columns"]
    pool, columns = plan(x, T, S, A)
    # 分组在上面定完。现在才读真素数表，先取两端分开的计数。
    prime = sieve(5*x//4 - 2, x)
    out = []
    for a, holes, z, cells in columns:
        counts = []
        for s, v in cells.items():
            left_count = sum(prime[y] for y in v)
            right_count = sum(prime[s-y] for y in v)
            gap = left_count + right_count - len(v)
            assert gap > 0
            counts.append(dict(s=s, size=len(v), upper=left_count, lower=right_count, guaranteed=gap))
        # 独立审计环节才看直接配对。
        audit = {t: sum(prime[y] * prime[t-y] for y in z) for t in sorted(T)}
        hits = {t for t, count in audit.items() if count}
        assert hits == S - {a} and all(audit[c["s"]] >= c["guaranteed"] for c in counts)
        out.append(dict(omit=a, blocked=holes, retained=len(z), cells=counts,
                        audit=audit, accepted=[any(m <= hits for m in law) for law in (F,G)]))
    passed = [sum(r["accepted"][j] for r in out) for j in [0, 1]]
    assert passed[0] == 0 < passed[1]
    result = dict(index=i, x=x, T=sorted(T), S=sorted(S), A=A, columns=out,
                  accepted_columns=passed, min_gap=min(c["guaranteed"] for r in out for c in r["cells"]))
    if i == 8:
        result["control"] = controls(x, data, T, pool, prime, columns[0])
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请使用未关断 assert 的 Python")
    tables, matching, shadow = [read(name) for name in SOURCES]
    rows = [run(i, tables[i], matching[i], shadow["X42"][i]) for i in CASES]
    facts = [c for row in rows for r in row["columns"] for c in r["cells"]]
    print(json.dumps(dict(scope="已见五例。分列取同一张表的局部命中，每列不受整表配额约束。"
                          "真值配对只作事后核对。对照复用旧报告，允许重排上端标签。",
                          source_sha256=SOURCES, moduli=MODS, screen=BOUND,
                          columns=sum(len(row["columns"]) for row in rows),
                          cells=len(facts), min_gap=min(c["guaranteed"] for c in facts),
                          gross_side_entries=sum(2*c["size"] for c in facts), cases=rows),
                     ensure_ascii=False, indent=2))
