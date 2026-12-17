"""Read the archived matrices, or also compare every entry with a fresh X48 binary."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from expected import BOUNDARY, SMALL, TRANSFER, comparison, direct, rotation, window


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "X48"


def check_binary(binary, rows):
    def root(n, k):
        x = 1
        while (x+1)**k <= n:
            x += 1
        return x

    requests = [f"{n} {root(n, 8)} {root(n, 3)}\n" for n in (r["N"] for r in rows)]
    lines = subprocess.run([binary, "swapS"], input="".join(requests), text=True,
                           check=True, capture_output=True).stdout.splitlines()
    for row, line in zip(rows, lines, strict=True):
        n, *fields = map(int, line.split())
        assert n == row["N"] and len(fields) == 35
        assert fields[:32] == sum(row["real"] + row["rot210"], []), n
        if "moves" in row:
            assert fields[32:34] == row["moves"], n
        if "SS_moves" in row:
            assert fields[-1] == row["SS_moves"], n


def stats(batch):
    def counts(key):
        tests = [comparison(r[key]) for r in batch]
        return dict(passes=sum(a <= b for a, b, _ in tests),
                    PP=sum(c for _, _, c in tests),
                    misses=[r["N"] for r, (a, b, _) in zip(batch, tests) if a > b])

    return dict(size=len(batch), positions=sum(len(window(r["N"])) for r in batch),
                rotation_hits=sum(rotation(r["N"])[0] for r in batch),
                equal_matrices=sum(r["real"] == r["rot210"] for r in batch),
                real=counts("real"), rot210=counts("rot210"))


def run(binary):
    old = json.loads((SOURCE / "short.json").read_text())["cases"]
    cal = json.loads((SOURCE / "calibration.json").read_text())
    fresh = cal["cases"]
    archived = old + fresh
    ns = [r["N"] for r in archived]
    assert len(ns) == len(set(ns)) == 87
    assert ns[:13] == SMALL and ns[75:] == TRANSFER and set(ns).isdisjoint(BOUNDARY)
    assert cal["asymptotic"]["shift"] == "1/50"
    for row in archived:
        n = row["N"]
        assert row["length"] == len(window(n))
        assert list(map(sum, row["real"])) == list(map(sum, row["rot210"]))
        for key in ("real", "rot210"):
            t = row[key]
            assert sum(map(sum, t)) == row["length"]
            assert list(zip(*t)) == list(map(tuple, t))
            if n in SMALL:
                assert t == direct(n)[key]
    for r in fresh:
        t = [line.copy() for line in r["real"]]
        for i in (0, 2):
            t[i][i] -= 2*r["SS_moves"]
            t[i][2-i] += 2*r["SS_moves"]
        assert t == r["SS_table"] and min(map(min, t)) >= 0

    boundary = [direct(n) for n in BOUNDARY]
    if binary:
        check_binary(binary, archived + boundary)
    cases = []
    for r in [direct(2246), *boundary]:
        n = r["N"]
        a, b, pp = comparison(r["real"])
        fixed, energy = rotation(n)
        cases.append(dict(**r, length=len(window(n)), rotation_hits=fixed, square=energy,
                          lhs=str(a), rhs=str(b), excess=str(a-b), ordered_PP=pp))
    assert boundary[0]["real"] == boundary[0]["rot210"]
    assert boundary[0]["rotated_PP_sums"] == {"1050": 20, "1470": 24}
    assert boundary[1]["real"] != boundary[1]["rot210"]
    all_counts = stats(archived)
    original = cal["including_small"][0]
    assert original["real_miss"] == all_counts["real"]["misses"]
    assert original["rotation_miss"] == all_counts["rot210"]["misses"]
    synthetic = [comparison(r["SS_table"]) for r in fresh]
    provenance = {f: hashlib.sha256((SOURCE / f).read_bytes()).hexdigest()
                  for f in ("short.cpp", "blocks.h", "short.json", "calibration.json",
                            "calibration-plan.json")}
    return dict(inputs=provenance, all87=all_counts, transfer=stats(fresh),
                swapped=dict(passes=sum(a <= b for a, b, _ in synthetic),
                             PP=sum(c for _, _, c in synthetic)),
                cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", help="compiled experiments/X48/short.cpp")
    parser.add_argument("--check", action="store_true", help="compare with the frozen report")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use Python without -O to run the checks")
    result = run(args.binary)
    if args.check:
        assert result == json.loads((HERE / "report.json").read_text())
        print("OK: 87 archived, 16 direct" + (", 90 binary" if args.binary else ""))
    else:
        print(json.dumps(result, ensure_ascii=False, indent=2))
