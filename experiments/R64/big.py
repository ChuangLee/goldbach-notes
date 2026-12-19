"""Reproduce the two tables for job 527 on macOS, with only stdlib + Accelerate."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
S = (2., 2.25, 2.5, 3., 4.)
GAPS = (1, 2, 3, 4, 5, 6, 7, 15, 105)


def load(name):
    return json.loads((HERE / name).read_text())


def check(value, ref, digits=4):
    if abs(value - ref) > 0.500001 * 10**-digits:
        raise ValueError(f"{value} disagrees with {ref}")


def second(r, group="all"):
    return r[group]["var"] + r[group]["mean"]**2


def build(exe, last):
    def run(first, end, s):
        raw = subprocess.check_output([exe, str(first), str(end), str(s)], text=True)
        return list(map(json.loads, raw.splitlines()))

    # All prime windows come from the same three squares. Each rough window
    # requires a new sieve, including s=2.
    disp = {"J": last + 1, "primes": {}}
    primes = disp["primes"]
    rough = {}
    for r in run(19, last, 0):
        b = str(r.pop("b"))
        if "half" in r:
            primes[b]["half_side"] = r
            continue
        r.pop("s")
        radius, cap = r.pop("radius"), r.pop("cap")
        if not radius:
            r["mean_R"] = r.pop("mean_count")
            primes[b] = r
        else:
            primes[b]["local_capped" if cap else "local_full"] = second(r)
    old = load("disp.json")["primes"]
    for b in sorted(old.keys() & primes.keys()):
        for group in ("all", "div3", "not3", "div15", "pow_free"):
            for name, val in old[b][group].items():
                check(primes[b][group][name], val)
        for val, ref in zip(primes[b]["acf"], old[b]["acf"], strict=True):
            check(val, ref)
        check(primes[b]["mean_R"], old[b]["mean_R"], 1)
    old = load("rough.json")
    for b in (19, 21, 23, 24, 25, 27, 29):
        if b > last:
            break
        table = rough[str(b)] = {}
        for s in S + ((6.,) if b in (21, 24) else ()):
            rows = {r["radius"]: r for r in run(b, b, s)}
            r = rows[1024]
            item = dict(z=r["cap"], D=second(r), D_div3=second(r, "div3"),
                        D_not3=second(r, "not3"), meanG=r["mean_count"],
                        acf=[r["acf"][GAPS.index(g)] for g in (1, 2, 3, 15)],
                        D_128=second(rows[128]), D_8192=second(rows[8192]),
                        max_roundoff=r["max_roundoff"])
            if str(b) in old:
                ref = old[str(b)][str(s)]
                for name in ("z", "meanG", "D", "D_div3", "D_not3"):
                    check(item[name], ref[name], 1 if name in ("z", "meanG") else 4)
                for v, w in zip(item["acf"], ref["acf"], strict=True):
                    check(v, w)
            table[str(s)] = item
    return disp, rough


def validate(disp, rough):
    for b, r in disp["primes"].items():
        if r["all"]["n"] != 1 << (int(b)-1) or r["half_side"]["half"]["n"] != r["all"]["n"]:
            raise ValueError(f"window {b} incomplete")
        if not math.isfinite(r["all"]["var"]) or r["max_roundoff"] >= 0.01:
            raise ValueError(f"bad prime output in window {b}")
    for b, row in rough.items():
        for s, r in row.items():
            check(r["z"], (1.5 * (1 << int(b))) ** (1 / float(s)), 8)
            if r["max_roundoff"] >= 0.01 or not 0 < r["D"] < 1:
                raise ValueError((b, s))
    if "29" in disp["primes"]:
        d = disp["primes"]["29"]["all"]["var"]
        print("1b1456", "hit" if 0.295 <= d <= 0.320 else "miss", d)
    print("b  D_prime  rough values in increasing s")
    for b, r in disp["primes"].items():
        print(b, round(r["all"]["var"], 9),
              *[round(t["D"], 9) for t in rough.get(b, {}).values()])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small", action="store_true", help="check through b=23 without writing")
    parser.add_argument("--write", action="store_true", help="replace only the two -big.json tables")
    args = parser.parse_args()
    if args.small and args.write:
        parser.error("--small is read-only")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "r64"
        subprocess.run(["/usr/bin/clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        HERE / "big.cpp", "-framework", "Accelerate", "-o", exe], check=True)
        disp, rough = build(exe, 23 if args.small else 29)
    validate(disp, rough)
    if args.write:
        for name, obj in (("disp-big.json", disp), ("rough-big.json", rough)):
            (HERE / name).write_text(json.dumps(obj, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
