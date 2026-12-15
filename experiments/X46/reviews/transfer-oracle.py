"""[B] X46 held-out transfer test. Python 3.10+, no external packages.

input dev|test prints only the problem. reveal dev|test prints the reference
answers after checking the commitment. The reference deliberately tries every
literal one- and two-mask choice, including equivalent choices.
"""

import argparse
import hashlib
from itertools import combinations
import json
from math import gcd, isqrt, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
PLAN = HERE / "transfer-plan.json"
ROOT = HERE.parents[2]


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def digest(obj):
    return hashlib.sha256(encode(obj).encode()).hexdigest()


def primes(lo, hi):
    return [n for n in range(max(2, lo), hi + 1)
            if all(n % j for j in range(2, isqrt(n) + 1))]


def problem(plan, split):
    source = plan["source"]
    raw = (ROOT / source["file"]).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == source["sha256"]
    spec = plan["splits"][split]
    B, d = spec["B"], spec["d"]
    row, = [r for r in json.loads(raw) if r["B"] == B]
    z, U = row["z"], row["U"]
    assert z**3 <= 3*B//4 < (z+1)**3 and U == (3*B//4-1)//(z+1)
    inner = primes(z+1, U)
    mods = primes(B+1, 2*B)[:row["columns"]]
    assert len(mods) == len(inner)+32
    vectors = row["vectors_hex"][:d]
    basis = [int(s, 16) for s in vectors]
    assert len(basis) == d and all(0 < v < 1 << len(mods) for v in basis)
    flips = [sum(((v >> i) & 1) << j for j, v in enumerate(basis))
             for i in range(len(mods))]

    def word(b):
        result = 0
        for ell, flip in zip(mods, flips):
            if flip and pow(b, (ell-1)//2, ell) == ell-1:
                result ^= flip
        return result

    assert len({word(q) for q in inner}) == 1
    small = prod(primes(2, z))
    rows = [[b, word(b)] for b in range(B//8+1, 3*B//4) if gcd(b, small) == 1]
    return dict(id=split, B=B, d=d, vectors_hex=vectors, rows=rows,
                targets=list(range(B//2+2, B+1, 2)), ks=[1, 2],
                thresholds=spec["thresholds"])


def raw_supports(problem):
    address = [0]
    for v in problem["vectors_hex"]:
        address += [x ^ int(v, 16) for x in address]
    return address


def observe(problem, masks, address):
    """Literal OR at each endpoint, followed by integer representation counts."""
    support = 0
    for m in masks:
        support |= address[m]
    B = problem["B"]
    left = right = 0
    for b, w in problem["rows"]:
        if any((m & w).bit_count() % 2 for m in masks):
            left |= 1 << b
            right |= 1 << (B-b)
    counts = [(left & (right >> (B-n))).bit_count() for n in problem["targets"]]
    return support.bit_count(), counts


def oracle(problem):
    address = raw_supports(problem)
    targets = problem["targets"]
    # Independent enumeration. One matrix row per literal choice, one column
    # per target. The two summaries below differ only in quantifier order.
    table = []
    answers, scan = [], []
    for k in problem["ks"]:
        for choice in combinations(range(1, 1 << problem["d"]), k):
            cost, counts = observe(problem, choice, address)
            table.append((cost, choice, counts))
        table.sort()
        scan.append([k, len(table), len(table)*len(targets)])
        for t in problem["thresholds"]:
            pending = list(range(len(targets)))
            local = joint = None
            witness = []
            for cost, choice, counts in table:
                if pending:
                    pending = [i for i in pending if counts[i] < t]
                    if not pending:
                        local = cost
                if min(counts) >= t:
                    joint = cost
                    witness = list(choice)
                    break
            assert joint is None or local <= joint
            answers.append(dict(k=k, t=t, local=local, joint=joint, masks=witness))
    return dict(id=problem["id"], answers=answers, scan=scan,
                local_equals_joint=sum(r["local"] == r["joint"] for r in answers))


def check_answers(problem, gold, report):
    assert report["id"] == problem["id"]
    got = {(r["k"], r["t"]): r for r in report["answers"]}
    expected = {(r["k"], r["t"]): r for r in gold["answers"]}
    assert len(got) == len(report["answers"]) and got.keys() == expected.keys()
    address = raw_supports(problem)
    for pair, truth in expected.items():
        r = got[pair]
        assert (r["local"], r["joint"]) == (truth["local"], truth["joint"]), pair
        masks = r["masks"]
        if truth["joint"] is None:
            assert masks == [], pair
        else:
            assert 1 <= len(masks) <= r["k"] and len(set(masks)) == len(masks), pair
            assert all(type(x) is int and 0 < x < len(address) for x in masks), pair
            cost, counts = observe(problem, masks, address)
            assert cost == truth["joint"] and min(counts) >= r["t"], pair


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O to keep the checks enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["input", "reveal", "check"])
    parser.add_argument("split", choices=["dev", "test"])
    parser.add_argument("submission", type=Path, nargs="?")
    args = parser.parse_args()
    plan = json.loads(PLAN.read_text(encoding="utf-8"))
    spec = plan["splits"][args.split]
    data = problem(plan, args.split)
    assert digest(data) == spec["input_sha256"]
    if args.action == "input":
        print(encode(data))
        return
    truth = oracle(data)
    assert digest(truth) == spec["answer_sha256"]
    check_answers(data, truth, truth)
    if args.action == "reveal":
        print(encode(truth))
        return
    if args.submission is None:
        parser.error("check requires a JSON submission path")
    report = json.loads(args.submission.read_text(encoding="utf-8"))
    check_answers(data, truth, report)
    print(encode(dict(id=args.split, checked=len(truth["answers"]))))


if __name__ == "__main__":
    main()
