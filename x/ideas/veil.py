"""从远离中心的双位置计数读出秩与模二秩。Python 3.9+，标准库。"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from math import isqrt

HERE = Path(__file__).resolve().parent


def primes(n):
    a = bytearray([1]) * n
    a[:3] = bytes(3)
    for p in range(2, isqrt(n-1)+1):
        if p == 2 or a[p]:
            a[p*p::p] = bytes(len(a[p*p::p]))
    return a


class Remote:
    """仅返回两个位置的合计，拒绝所有过近的和。"""
    def __init__(self, data, d, margin):
        self._a = data
        self.n, self.d, self.margin = len(data), d, margin
        self.min_lag = 3*self.n
        self.queries = 0

    def __call__(self, i, j):
        lag = abs(i-j)
        if lag <= self.margin:
            raise ValueError("触及禁区")
        self.queries += 1
        self.min_lag = min(self.min_lag, lag)
        n, a, d = self.n, self._a, self.d
        def at(t):
            return a[t] if 0 <= t < n else 0
        return at(i)*at(n-j) + at(i+d)*at(n-j-d)


def block(ask, rows, cols):
    return tuple(ask(i, j) for i in rows for j in cols)


def anchors(ask, l, r):
    """在两个相隔的窄窗内只用合法读数寻找单位子块。"""
    n, d = ask.n, ask.d
    def near(frac):
        start = (n*frac//100) | 1
        return range(start, min(start+512, start+n//50), 2)
    for i in near(l):
        rows = (i, i-d)
        for j in near(r):
            cols = (j, j-d)
            if block(ask, rows, cols) == (1,0,0,1):
                yield rows, cols


def calibrate(ask):
    zero = (0,0,0,0)
    right = list(anchors(ask, 72, 97))
    for a,b in anchors(ask, 1, 26):
        for c,d in right:
            if (block(ask,a,c) == block(ask,c,a) == zero
                and block(ask,b,d) == block(ask,d,b) == zero):
                return ((a,b),(c,d))
    raise ValueError("在所选窄窗中未找到两组独立的单位子块")


def decode(ask):
    n, d = ask.n, ask.d
    pairs = calibrate(ask)
    counts = Counter()
    for i in range(1-d, n, 2):
        for rows, cols in pairs:
            if min(abs(i-t) for t in rows+cols) > ask.margin:
                # U=I 时，CUR 补全所缺的一个位置。
                k = sum(ask(i,c)*ask(r,i) for r,c in zip(rows,cols))
                if not 0 <= k <= 2:
                    raise ValueError("超出二元双位置模型")
                counts[k] += 1
                break
        else:
            raise ValueError("没有远处的参考块")
    return dict(d=d, margin=ask.margin, min_lag=ask.min_lag, queries=ask.queries,
                anchors=pairs, rank_Q=2+counts[1]+counts[2], rank_mod2=2+counts[1],
                torsion_2=counts[2], ordered=(counts[1]+2*counts[2])//2)


def rank(rows, mod=0):
    from fractions import Fraction
    a = [[Fraction(x) if not mod else x % mod for x in r] for r in rows]
    k = 0
    for j in range(len(a[0])):
        i = next((i for i in range(k,len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[k],a[i] = a[i],a[k]
        for i in range(k+1,len(a)):
            if not a[i][j]:
                continue
            z = a[i][j] if mod else a[i][j]/a[k][j]
            a[i] = [((x-z*y)%mod if mod else x-z*y) for x,y in zip(a[i],a[k])]
        k += 1
    return k


def small():
    # 直接消元，独立核对小支撑。每个例子都有单位参考行列。
    n = 44
    for support,d,want in [({5,11,33,39,17,21},6,(8,6)),
                            ({5,11,17,21},6,(2,2))]:
        data = bytearray(int(i in support) for i in range(n))
        ask = Remote(data,d,0)
        sites = range(1-d,n,2)
        arr = [[0 if i==j else ask(i,j) for j in sites] for i in sites]
        result = rank(arr),rank(arr,2)
        if result != want:
            raise ValueError(f"小支撑 {result} != {want}")
        print("直接消元",sorted(support),result)


def run(repo):
    folder = repo/"experiments"/"M39"
    n = json.loads((folder/"result.json").read_text())["n"]
    raw = (folder/"hole.bin").read_bytes()
    hole = bytearray(n)
    hole[1::2] = bytes((raw[k//8] >> (k%8)) & 1 for k in range(n//2))
    result = dict(n=n,hole_sha256=sha256(raw).hexdigest(),cases=[])
    for key,data in (("original",primes(n)),("hole",hole)):
        for d in (2,6):
            row = decode(Remote(data,d,n//5))
            print(key,d,row["rank_Q"],row["rank_mod2"],row["ordered"],row["min_lag"])
            result["cases"].append(dict(name=key,**row))
    return json.dumps(result,indent=2)+"\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, help="goldbach-notes 工作树，供重读 M39")
    parser.add_argument("--write", action="store_true", help="重建 veil.json")
    args = parser.parse_args()
    small()
    if args.repo:
        report = run(args.repo)
        if args.write:
            (HERE/"veil.json").write_text(report,encoding="utf-8")
        elif report != (HERE/"veil.json").read_text(encoding="utf-8"):
            raise ValueError("M39 重放差异")
