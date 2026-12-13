"""从单比特表恢复支撑集上的有向简单圈数。只需 Python 3.9+。"""
import argparse
from collections import Counter
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def subwords(mask):
    """枚举包含最低位的全部非空子集。"""
    first = mask & -mask
    rest = mask ^ first
    piece = rest
    while True:
        yield first | piece
        if not piece:
            return
        piece = (piece - 1) & rest


def recover(table):
    """表按字母掩码排列，有响应为 1。返回各子集主子式与简单圈总权。"""
    size = len(table)
    if not size or size & (size - 1) or table[0] or any(b not in (0, 1) for b in table):
        raise ValueError("需要空词无响应、长度为 2 的幂的二元表")
    minors = [1 - b for b in table]
    for i in range(size.bit_length()-1):
        bit = 1 << i
        for mask in range(size):
            if mask & bit:
                minors[mask] -= minors[mask ^ bit]
    loops = [0]*size
    for mask in range(1, size):
        value = minors[mask]
        for part in subwords(mask):
            if part != mask:
                sign = (-1)**(bin(part).count("1")-1)
                value -= sign*loops[part]*minors[mask ^ part]
        loops[mask] = (-1)**(bin(mask).count("1")-1)*value
    return minors, loops


def cycle_model(matrix):
    """从独立给出的非负方向矩阵直接数简单圈，最小下标作为起点。"""
    size = len(matrix)
    counts = [0]*(1 << size)
    for start in range(size):
        paths = {(1 << start, start):1}
        while paths:
            longer = Counter()
            for (mask, last), ways in paths.items():
                counts[mask] += ways * matrix[last][start]
                for j in range(start+1, size):
                    if not (mask >> j & 1) and matrix[last][j]:
                        longer[mask | (1 << j), j] += ways * matrix[last][j]
            paths = longer
    return counts


def read_case(row):
    width = len(row["labels"])
    packed = bytes.fromhex(row["bits_le"])
    size = 1 << width
    if len(packed) != (size+7)//8 or int.from_bytes(packed, "little") >> size:
        raise ValueError("信号位数不符")
    return [(packed[i//8] >> (i % 8)) & 1 for i in range(size)]


def describe(case):
    table = read_case(case)
    labels = case["labels"]
    def decode(mask):
        return sorted(x for i,x in enumerate(labels) if (mask>>i)&1)
    minors, counts = recover(table)
    if min(counts) < 0:
        raise ValueError("存在负圈数，该表不符合双图换位模型")
    smallest = []
    for m,v in enumerate(table):
        if v and all((b & m) != b for b in smallest):
            smallest.append(m)
    active = [m for m,c in enumerate(counts) if c]
    if any(counts[m] != 1 or len(decode(m))%2 for m in smallest):
        raise ValueError("极小响应的奇偶性或重数不符")
    visible = {x for m in smallest for x in decode(m)}
    encoded = {x for m in active for x in decode(m)}
    return dict(name=case["name"], table_size=len(table), audible=sum(table),
                minimal=[decode(m) for m in smallest],
                nonzero_minors=sum(x!=0 for x in minors[1:]),
                supports_by_size=dict(sorted(Counter(str(len(decode(m))) for m in active).items())),
                latent=sorted(encoded-visible),
                cycles=[dict(support=decode(m), count=counts[m]) for m in active])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="重建 loops.json")
    args = parser.parse_args()
    data = json.loads((HERE/"signals.json").read_text(encoding="utf-8"))
    reports = []
    for case in data["cases"]:
        report = describe(case)
        if case["name"] == "join":
            labels = case["labels"]
            for word, bit in enumerate(read_case(case)):
                a, b, c, d, e, f = ((word >> labels.index(x)) & 1 for x in (28727,29219,23,29951,29993,89))
                if a*b*(1-c)+a*c*d*e*(1-f) != bit:
                    raise ValueError("join 开关表达式不符")
        cases = cycle_model(case["order_matrix"])
        if cases != recover(read_case(case))[1]:
            raise ValueError(f"{case['name']} 有向图与一位表结果不同")
        print(report["name"], report["table_size"], len(report["minimal"]),
              len(report["cycles"]), "额外字母", report["latent"])
        reports.append(report)
    result = json.dumps(reports,ensure_ascii=False,indent=2)+"\n"
    out = HERE/"loops.json"
    if args.write:
        out.write_text(result,encoding="utf-8")
    elif result != out.read_text(encoding="utf-8"):
        raise ValueError("loops.json 与重放结果不符")


if __name__ == "__main__":
    main()
