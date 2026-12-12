"""Recompute every affine orbit representative directly in a cyclotomic field."""

import csv
import subprocess
from pathlib import Path

from enumerate import affine_orbits


def points(value):
    return tuple(map(int, value.split(",")))


def verify():
    catalog = Path(__file__).with_name("zero-orbits.tsv")
    with catalog.open(encoding="utf-8") as source:
        zeros = {(int(row["M"]), points(row["row_rep"]), points(row["col_rep"]))
                 for row in csv.DictReader(source, delimiter="\t")}

    commands = []
    cases = []
    for n in range(2, 13):
        commands.append(f"z=Mod(x,polcyclo({n}));")
        for k in range(1, n):
            reps = affine_orbits(n, k)
            for rows, _ in reps:
                for cols, _ in reps:
                    cases.append((n, rows, cols))
                    commands.append(
                        f"r={list(rows)};c={list(cols)};"
                        f"print(matdet(matrix({k},{k},i,j,z^(r[i]*c[j])))==0);"
                    )

    run = subprocess.run(["gp", "-q", "-f"], text=True, capture_output=True,
                         input="\n".join(commands) + "\n", check=True)
    if run.stderr:
        raise RuntimeError(run.stderr)
    found = set()
    for case, answer in zip(cases, run.stdout.splitlines(), strict=True):
        if answer == "1":
            found.add(case)
        elif answer != "0":
            raise ValueError(f"Unexpected GP output for {case}: {answer}")
    if found != zeros:
        raise ValueError(f"First catalog mismatch: {min(found ^ zeros)}")
    print(f"PARI/GP agreed on all {len(cases)} orbit pairs, including {len(found)} zeros.")


if __name__ == "__main__":
    verify()
